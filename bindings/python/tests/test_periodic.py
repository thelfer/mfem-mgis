"""Reproduction of the two-layer cube test with python.

This reproduces the C++ test ``TwoLayerCube`` (test case 0) for the
``IsotropicLinearElasticity`` behaviour: a periodic unit cube made of two
layers, split at x = 0.5, is subject to an imposed macroscopic strain. The
mesh is ``cube_2mat_per.mesh``: opposite faces are identified, so the mesh
has no boundary and the periodicity is enforced by the
``PeriodicNonLinearEvolutionProblem`` constructor, which fixes the node
shared by the corners of the computation domain.

The solution of this problem is known analytically: the strain is uniform
within each layer and the stress is uniform over the whole cube. The strain
and the stress held by the materials are checked against the analytical
solution with numpy. The ``update`` and ``revert`` methods are exercised at
the end of the test: the time step is discarded, solved again and committed.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable and the directory containing the meshes by the ``MESHES_DIRECTORY``
one. The computation test is skipped if one of them is not set; the error
handling tests use a generated unit cube and are always performed.
"""

import os
import unittest

import numpy as np

import mgis.behaviour

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")
MESHES = os.environ.get("MESHES_DIRECTORY")


def build_generated_problem():
    """Return a periodic problem defined on a generated unit cube made of a
    single hexahedron, like tests/mesh/cube.mesh."""
    return mfem_mgis.PeriodicNonLinearEvolutionProblem(
        {"MeshGenerator": {"CartesianMesh": {
            "SpaceDimension": 3,
            "Lengths": [1.0, 1.0, 1.0],
            "CenterPosition": [0.5, 0.5, 0.5],
            "NumberOfElements": [1, 1, 1],
            "Material": "Cube"}},
         "FiniteElementFamily": "H1",
         "FiniteElementOrder": 1,
         "UnknownsSize": 3},
        [0.0, 0.0, 0.0], [1.0, 1.0, 1.0])


# material properties of the two layers
LAMBDA = {1: 100.0, 2: 200.0}
MU = {1: 75.0, 2: 150.0}

# the macroscopic strain is E = [1, 0, 0, 0, 0, 0] at the end of the time
# step: the strain is [4/3, 0, 0, 0, 0, 0] in the layer made of material 1
# and [2/3, 0, 0, 0, 0, 0] in the layer made of material 2. The stress is
# uniform over the whole cube: [1000/3, 400/3, 400/3, 0, 0, 0]
STRAIN = {1: [4 / 3, 0, 0, 0, 0, 0], 2: [2 / 3, 0, 0, 0, 0, 0]}
STRESS = [1000 / 3, 400 / 3, 400 / 3, 0, 0, 0]


def build_problem(mesh_file):
    """Return a periodic problem defined on the given mesh."""
    return mfem_mgis.PeriodicNonLinearEvolutionProblem(
        {"MeshFileName": str(mesh_file),
         "FiniteElementFamily": "H1",
         "FiniteElementOrder": 1,
         "UnknownsSize": 3},
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 1.0])


def set_material(m, material):
    """Set the properties and the temperature of the given material."""
    mgis.behaviour.setMaterialProperty(
        m.s0, "FirstLameCoefficient", LAMBDA[material])
    mgis.behaviour.setMaterialProperty(
        m.s1, "FirstLameCoefficient", LAMBDA[material])
    mgis.behaviour.setMaterialProperty(m.s0, "ShearModulus", MU[material])
    mgis.behaviour.setMaterialProperty(m.s1, "ShearModulus", MU[material])
    mgis.behaviour.setExternalStateVariable(m.s0, "Temperature", 293.15)
    mgis.behaviour.setExternalStateVariable(m.s1, "Temperature", 293.15)


@unittest.skipUnless(
    LIBRARY and MESHES, "BEHAVIOUR_LIBRARY or MESHES_DIRECTORY is not set")
class TwoLayerCubeTest(unittest.TestCase):
    def test_two_layer_cube(self):
        problem = build_problem(os.path.join(MESHES, "unit_tests", "cube_2mat_per.mesh"))

        # mechanical behaviour: the dictionary form of addBehaviourIntegrator
        # accepts a list of materials
        identifiers = problem.addBehaviourIntegrator("Mechanics", {
            "Material": [1, 2],
            "Library": LIBRARY,
            "Behaviour": "IsotropicLinearElasticity"})
        self.assertEqual(len(identifiers), 2)

        m1 = problem.getMaterial(identifiers[0])
        m2 = problem.getMaterial(identifiers[1])
        set_material(m1, 1)
        set_material(m2, 2)

        # the macroscopic strain grows linearly with time: at the end of the
        # time step [0, 1], it is equal to [1, 0, 0, 0, 0, 0], like in the
        # C++ test case 0. Each component is described by the parameters of
        # a loading evolution
        problem.setMacroscopicGradientsEvolution([
            {"Formula": {"Formula": "t"}},
            {"Formula": {"Formula": "0"}},
            {"Formula": {"Formula": "0"}},
            {"Formula": {"Formula": "0"}},
            {"Formula": {"Formula": "0"}},
            {"Formula": {"Formula": "0"}}])

        # solvers
        problem.setLinearSolver("CGSolver", {
            "VerbosityLevel": 0,
            "AbsoluteTolerance": 1e-12,
            "RelativeTolerance": 1e-12,
            "MaximumNumberOfIterations": 5000})
        problem.setSolverParameters({
            "VerbosityLevel": 0,
            "RelativeTolerance": 1e-12,
            "AbsoluteTolerance": 1e-12,
            "MaximumNumberOfIterations": 10})

        problem.solve(0.0, 1.0)

        # the macroscopic gradients at the end of the time step
        self.assertTrue(np.allclose(
            problem.getMacroscopicGradients(0.0, 1.0),
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))

        # the strain is uniform within each layer and the stress is uniform
        # over the whole cube: they are checked against the analytical
        # solution. The state defaults to the end of the time step
        for m, material in ((m1, 1), (m2, 2)):
            strain = mfem_mgis.getGradient(m, "Strain").asNumpy()
            stress = mfem_mgis.getThermodynamicForce(m, "Stress").asNumpy()
            self.assertEqual(strain.shape[1], 6)
            # the absolute tolerance accounts for the round-off of the
            # resolution: the strain noise is amplified by the stiffness in
            # the stress
            self.assertTrue(np.allclose(
                strain, np.tile(STRAIN[material], (strain.shape[0], 1)),
                rtol=1e-7, atol=1e-8))
            self.assertTrue(np.allclose(
                stress, np.tile(STRESS, (stress.shape[0], 1)),
                rtol=1e-7, atol=1e-8))

        # the time step can be discarded or committed: revert restores the
        # state at the beginning of the time step and update commits the
        # state at the end of the time step
        problem.revert()
        # the resolution is performed again from the reverted state
        problem.solve(0.0, 1.0)
        problem.update()
        strain = mfem_mgis.getGradient(m1, "Strain").asNumpy()
        self.assertTrue(np.allclose(
            strain, np.tile(STRAIN[1], (strain.shape[0], 1)),
            rtol=1e-7, atol=1e-8))


class PeriodicNonLinearEvolutionProblemTest(unittest.TestCase):
    @unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
    def test_invalid_number_of_macroscopic_gradients(self):
        # the behaviours expect 6 components: the error is reported by the
        # resolution
        problem = build_generated_problem()
        problem.addBehaviourIntegrator("Mechanics", {
            "Material": 1,
            "Library": LIBRARY,
            "Behaviour": "IsotropicLinearElasticity"})
        set_material(problem.getMaterial(1, 0), 1)
        problem.setLinearSolver("UMFPackSolver", {})
        for size in (3, 60):
            with self.subTest(size=size):
                problem.setMacroscopicGradientsEvolution([0.0] * size)
                with self.assertRaises(RuntimeError) as cm:
                    problem.solve(0.0, 1.0)
                self.assertIn("number of components", str(cm.exception))

    def test_class_is_exposed(self):
        self.assertTrue(
            hasattr(mfem_mgis, "PeriodicNonLinearEvolutionProblem"))
        self.assertTrue(issubclass(
            mfem_mgis.PeriodicNonLinearEvolutionProblem,
            mfem_mgis.NonLinearEvolutionProblem))

    def test_constructor_with_corners(self):
        problem = build_generated_problem()
        # the problem behaves like a non linear evolution problem
        self.assertEqual(problem.getMaterialsIdentifiers(1), [1])

    def test_constructor_with_boundary_condition_type(self):
        # the zero value is imposed on the displacement field at xmin
        problem = mfem_mgis.PeriodicNonLinearEvolutionProblem(
            {"MeshGenerator": {"CartesianMesh": {
                "SpaceDimension": 3,
                "Lengths": [1.0, 1.0, 1.0],
                "CenterPosition": [0.5, 0.5, 0.5],
                "NumberOfElements": [1, 1, 1],
                "Material": "Cube"}},
             "UnknownsSize": 3},
            mfem_mgis.BoundaryConditionType.FIX_XMIN)
        self.assertEqual(problem.getMaterialsIdentifiers(1), [1])
        # the type defaults to FIX_XMIN
        problem = mfem_mgis.PeriodicNonLinearEvolutionProblem(
            {"MeshGenerator": {"CartesianMesh": {
                "SpaceDimension": 3,
                "Lengths": [1.0, 1.0, 1.0],
                "CenterPosition": [0.5, 0.5, 0.5],
                "NumberOfElements": [1, 1, 1],
                "Material": "Cube"}},
             "UnknownsSize": 3})
        self.assertEqual(problem.getMaterialsIdentifiers(1), [1])

    def test_invalid_corners(self):
        params = {"MeshGenerator": {"CartesianMesh": {
            "SpaceDimension": 3,
            "Lengths": [1.0, 1.0, 1.0],
            "CenterPosition": [0.5, 0.5, 0.5],
            "NumberOfElements": [1, 1, 1],
            "Material": "Cube"}},
            "UnknownsSize": 3}
        # the corners shall have the same number of components
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.PeriodicNonLinearEvolutionProblem(
                params, [0.0, 0.0, 0.0], [1.0, 1.0])
        self.assertIn("same number of components", str(cm.exception))
        # the corners shall match the space dimension of the mesh
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.PeriodicNonLinearEvolutionProblem(
                params, [0.0, 0.0], [1.0, 1.0])
        self.assertIn("space dimension", str(cm.exception))

    def test_hypothesis_parameter_is_not_accepted(self):
        # the hypothesis is fixed to Tridimensional
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.PeriodicNonLinearEvolutionProblem(
                {"MeshGenerator": {"CartesianMesh": {
                    "SpaceDimension": 3,
                    "Lengths": [1.0, 1.0, 1.0],
                    "CenterPosition": [0.5, 0.5, 0.5],
                    "NumberOfElements": [1, 1, 1],
                    "Material": "Cube"}},
                 "UnknownsSize": 3, "Hypothesis": "PlaneStrain"},
                [0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
        self.assertIn("Hypothesis", str(cm.exception))

    def test_dirichlet_boundary_conditions_are_not_allowed(self):
        # Dirichlet boundary conditions are not allowed in periodic problems
        problem = build_generated_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addBoundaryCondition(
                "UniformDirichlet", {"Boundary": 1, "Component": 0})
        self.assertIn("invalid call", str(cm.exception))

    def test_macroscopic_gradients_without_evolution(self):
        # an exception is raised if the evolution has not been set
        problem = build_generated_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.getMacroscopicGradients(0.0, 1.0)
        self.assertIn("macroscopic gradients", str(cm.exception))

    def test_macroscopic_gradients_evolutions_errors(self):
        problem = build_generated_problem()
        # the list shall not be empty
        with self.assertRaises(RuntimeError) as cm:
            problem.setMacroscopicGradientsEvolution([])
        self.assertIn("empty", str(cm.exception))
        # each entry must be a factory argument: a unique entry associating
        # the type of the loading evolution to its parameters
        with self.assertRaises(RuntimeError):
            problem.setMacroscopicGradientsEvolution([{}])
        with self.assertRaises(RuntimeError):
            problem.setMacroscopicGradientsEvolution(
                [{"Formula": {"Formula": "t"}}, {"NoSuch": {}}])
        # an invalid formula is reported cleanly
        with self.assertRaises(RuntimeError):
            problem.setMacroscopicGradientsEvolution(
                [{"Formula": {"Formula": "t +"}}])

    def test_formula_shorthand(self):
        # the FormulaLoadingEvolution accepts a single string: the
        # specification {"Formula": "t"} is a shorthand for
        # {"Formula": {"Formula": "t"}}
        problem = build_generated_problem()
        problem.setMacroscopicGradientsEvolution([{"Formula": "t"}])
        gradients = problem.getMacroscopicGradients(0.0, 1.0)
        self.assertTrue(np.allclose(gradients, [1.0]))
        # the two forms are equivalent
        problem.setMacroscopicGradientsEvolution(
            [{"Formula": {"Formula": "t"}}])
        self.assertTrue(np.allclose(
            problem.getMacroscopicGradients(0.0, 1.0), gradients))
        # an invalid formula written in the shorthand form is reported
        with self.assertRaises(RuntimeError):
            problem.setMacroscopicGradientsEvolution([{"Formula": "t +"}])

    def test_constant_evolutions(self):
        # a raw number is converted to a ConstantLoadingEvolution
        problem = build_generated_problem()
        problem.setMacroscopicGradientsEvolution([0.0, 1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertTrue(np.allclose(
            problem.getMacroscopicGradients(0.0, 1.0),
            [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]))
        # {"Constant": value} is equivalent to a raw number
        problem.setMacroscopicGradientsEvolution([{"Constant": 5.0}])
        self.assertTrue(np.allclose(
            problem.getMacroscopicGradients(0.0, 1.0), [5.0]))
        # a string is not a valid specification
        with self.assertRaises(RuntimeError):
            problem.setMacroscopicGradientsEvolution(["t"])

    def test_update_and_revert_are_exposed(self):
        problem = build_generated_problem()
        # the methods are exposed on the periodic problem and on the base
        # class: they restore or commit the state at the beginning of the
        # time step
        for cls in (mfem_mgis.NonLinearEvolutionProblem,
                    mfem_mgis.PeriodicNonLinearEvolutionProblem):
            self.assertTrue(hasattr(cls, "update"))
            self.assertTrue(hasattr(cls, "revert"))
        problem.update()
        problem.revert()


if __name__ == "__main__":
    unittest.main()