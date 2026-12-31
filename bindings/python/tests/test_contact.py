"""Tests of the unilateral contact with friction.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable. The tests are skipped if it is not set.
"""

import os
import tempfile
import unittest

import mgis.behaviour

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")


def build_problem(friction_model, strategy="LagrangeMultipliers"):
    """Return a block pressed on a rigid line, then sheared."""
    problem = mfem_mgis.NonLinearEvolutionProblem({
        "MeshGenerator": {"CartesianMesh": {
            "SpaceDimension": 2, "Lengths": [1.0, 1.0],
            "CenterPosition": [0.5, 0.5], "NumberOfElements": [6, 6],
            "Material": "Block"}},
        "FiniteElementFamily": "H1", "FiniteElementOrder": 1,
        "UnknownsSize": 2, "Hypothesis": "PlaneStrain",
        "NonLinearSolver": {"ConstrainedNewton": {}}})
    problem.addBehaviourIntegrator("Mechanics", {
        "Material": "Block", "Library": LIBRARY,
        "Behaviour": "IsotropicLinearElasticity"})
    material = problem.getMaterial("Block", 0)
    for state in (material.s0, material.s1):
        mgis.behaviour.setMaterialProperty(
            state, "FirstLameCoefficient", 0.6)
        mgis.behaviour.setMaterialProperty(state, "ShearModulus", 0.4)
        mgis.behaviour.setExternalStateVariable(state, "Temperature", 293.15)
    for component, values in enumerate(({"0.0": 0.0, "1.0": 0.0, "2.0": 0.01},
                                        {"0.0": 0.0, "1.0": 0.01, "2.0": 0.01}
                                        )):
        evolution = f"displacement_{component}"
        problem.addLoadingEvolution(evolution, {"Data": {"Values": values}})
        problem.addBoundaryCondition("UniformDirichlet", {
            "Boundary": "bottom", "Component": component,
            "LoadingEvolution": evolution})
    problem.addBoundaryCondition("RigidBodyUnilateralContact", {
        "Body": {"Line": {"Origin": [0.0, 1.0], "Normal": [0.0, -1.0]}},
        "Boundaries": ["top"], "Strategy": strategy,
        "FrictionModel": {"Coulomb": friction_model}})
    problem.setLinearSolver("UMFPackSolver", {})
    problem.setSolverParameters({
        "VerbosityLevel": 0, "RelativeTolerance": 1e-10,
        "AbsoluteTolerance": 1e-14, "MaximumNumberOfIterations": 20})
    return problem


def compute_forces(method):
    """Return the resultant of the forces on the bottom at each time step."""
    with tempfile.TemporaryDirectory() as directory:
        output = os.path.join(directory, "forces.txt")
        problem = build_problem({"Method": method,
                                 "FrictionCoefficient": 0.3})
        problem.addPostProcessing("ComputeResultantForceOnBoundary", {
            "Boundary": "bottom", "OutputFileName": output})
        for t in (0.0, 1.0):
            problem.solve(t, 1.0)
            problem.executePostProcessings(t, 1.0)
            problem.update()
        del problem  # the output file is closed
        with open(output) as f:
            return [[float(v) for v in line.split()[1:]]
                    for line in f if not line.startswith("#")]


@unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
class ContactTest(unittest.TestCase):
    def test_friction_methods(self):
        # the resultant of the contact forces does not depend on the method
        reference = compute_forces("AugmentedLagrangian")
        # the block is pressed, then the friction is mobilised
        self.assertGreater(abs(reference[-1][1]), 1e-3)
        self.assertGreater(abs(reference[-1][0]), 1e-3)
        for method in ("InteriorPoint", "InteriorPointContact"):
            forces = compute_forces(method)
            self.assertEqual(len(forces), len(reference))
            for values, expected in zip(forces, reference):
                for value, e in zip(values, expected):
                    self.assertAlmostEqual(value, e, delta=1e-7)

    def test_elimination_is_rejected(self):
        problem = build_problem({"Method": "InteriorPointContact",
                                 "FrictionCoefficient": 0.3},
                                strategy="Elimination")
        with self.assertRaisesRegex(RuntimeError, "LagrangeMultipliers"):
            problem.solve(0.0, 1.0)


if __name__ == "__main__":
    unittest.main()
