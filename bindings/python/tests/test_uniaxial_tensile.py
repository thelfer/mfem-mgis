"""Reproduction of the uniaxial tensile test with python.

This reproduces the C++ test ``UniaxialTensileTest`` for the
``SaintVenantKirchhoffElasticity`` behaviour: the mesh is built with the
Cartesian mesh generator instead of being read from a file, the boundary
conditions are added with ``addBoundaryCondition``, the temperature is set
on the material states with the functions of the ``mgis.behaviour`` module
and the time loop is driven by ``Simulation``.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable; the test is skipped if it is not set.
"""

import os
import unittest

import mgis.behaviour

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")


@unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
class UniaxialTensileTest(unittest.TestCase):
    def test_uniaxial_tensile(self):
        # the mesh is generated, not read: a unit cube [0,1]^3 made of a
        # single hexahedron, like tests/cube.mesh. The generator names the
        # material and the boundaries so that they can be referred to by
        # name. Boundary attributes of MFEM's MakeCartesian3D: 1 bottom,
        # 2 front, 3 right, 4 rear, 5 left, 6 top.
        problem = mfem_mgis.NonLinearEvolutionProblem({
            "MeshGenerator": {"CartesianMesh": {
                "SpaceDimension": 3,
                "Lengths": [1.0, 1.0, 1.0],
                "CenterPosition": [0.5, 0.5, 0.5],
                "NumberOfElements": [1, 1, 1],
                "Material": "Cube",
                "Boundaries": {"bottom": "Ymin", "front": "Zmin",
                               "right": "Xmax", "left": "Xmin"}}},
            "FiniteElementFamily": "H1",
            "FiniteElementOrder": 1,
            "UnknownsSize": 3,
            "Hypothesis": "Tridimensional"})

        # mechanical behaviour: dictionary form of addBehaviourIntegrator
        identifiers = problem.addBehaviourIntegrator("Mechanics", {
            "Material": "Cube",
            "Library": LIBRARY,
            "Behaviour": "SaintVenantKirchhoffElasticity"})
        self.assertEqual(len(identifiers), 1)
        self.assertEqual(identifiers[0].material, 1)
        self.assertEqual(identifiers[0].id, 0)

        # MGIS requires the temperature to be set on the states of the
        # material before integrating. The states are MGIS
        # MaterialStateManager objects, which are manipulated with the
        # functions of the mgis.behaviour module
        material = problem.getMaterial("Cube", 0)
        mgis.behaviour.setExternalStateVariable(material.s0, "Temperature",
                                                293.15)
        mgis.behaviour.setExternalStateVariable(material.s1, "Temperature",
                                                293.15)
        self.assertTrue(mgis.behaviour.isExternalStateVariableDefined(
            material.s0, "Temperature"))
        self.assertTrue(mgis.behaviour.isExternalStateVariableDefined(
            material.s1, "Temperature"))

        # the piecewise axial displacement of the C++ test, registered as a
        # data-driven loading evolution: the linear interpolation through the
        # breakpoints reproduces the piecewise linear function exactly
        problem.addLoadingEvolution("axial", {"Data": {"Values": {
            "0.0": 0.0,
            "0.3": 0.009,
            "0.6": -0.021,
            "1.0": 0.019}}})

        # symmetry planes and imposed axial displacement
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "Xmin", "Component": 0})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "Ymin", "Component": 1})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "Zmin", "Component": 2})
        problem.addBoundaryCondition(
            "UniformDirichlet",
            {"Boundary": "Xmax", "Component": 0, "LoadingEvolution": "axial"})

        # solvers
        problem.setLinearSolver("CGSolver", {
            "VerbosityLevel": 0,
            "AbsoluteTolerance": 1e-12,
            "RelativeTolerance": 1e-12,
            "MaximumNumberOfIterations": 5000})
        problem.setSolverParameters({
            "VerbosityLevel": 0,
            "RelativeTolerance": 1e-12,
            "AbsoluteTolerance": 0.0,
            "MaximumNumberOfIterations": 10})

        # 100 time steps over [0, 1], like the C++ test
        simulation = mfem_mgis.Simulation(
            problem, [i / 100.0 for i in range(101)])
        status, _ = simulation.run()
        self.assertEqual(status, mfem_mgis.ExitStatus.success)


if __name__ == "__main__":
    unittest.main()