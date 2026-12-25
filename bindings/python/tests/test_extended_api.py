"""Functional tests of the python bindings of the MFEM/MGIS library.

These tests exercise the API needed to run the ported manta demos: the
`Grid` mesh generator, the material state, the boundary conditions and the
resolution methods. They only check that the calls succeed or fail as
expected; the numerical results are checked by the demo test-suite installed
in `share/mfem-mgis/test-suite`.
"""

import unittest

import mfem_mgis


def build_grid_problem(**kwargs):
    """builds a 2D plane strain problem on a Cartesian grid"""
    params = {
        "MeshGenerator": "Grid",
        "SpaceDimension": 2,
        "Lengths": [1.0, 1.0],
        "NumberOfElements": [4, 4],
        "FiniteElementFamily": "H1",
        "FiniteElementOrder": 1,
        "UnknownsSize": 2,
        "Hypothesis": "PlaneStrain",
        "Materials": {"beam": 1},
        "Boundaries": {"left": 4, "right": 2, "bottom": 1, "top": 3},
    }
    params.update(kwargs)
    return mfem_mgis.NonLinearEvolutionProblem(params)


class ExtendedApiTest(unittest.TestCase):
    def test_module_level_names_are_exposed(self):
        for name in (
            "TimeStepStage",
            "Material",
            "MaterialStateManager",
            "setMaterialProperty",
            "setExternalStateVariable",
            "AbstractBoundaryCondition",
            "AbstractDirichletBoundaryCondition",
            "UniformDirichletBoundaryCondition",
            "UniformImposedPressureBoundaryCondition",
            "FiniteElementDiscretization",
        ):
            self.assertTrue(hasattr(mfem_mgis, name), f"missing name: {name}")

    def test_time_step_stage(self):
        self.assertTrue(
            hasattr(mfem_mgis.TimeStepStage, "BEGINNING_OF_TIME_STEP"))
        self.assertTrue(
            hasattr(mfem_mgis.TimeStepStage, "END_OF_TIME_STEP"))

    def test_grid_problem_can_be_built(self):
        # the Grid mesh generator is used instead of a mesh file
        problem = build_grid_problem()
        self.assertIsNotNone(problem)

    def test_grid_problem_kwargs_form(self):
        problem = mfem_mgis.NonLinearEvolutionProblem(
            MeshGenerator="Grid",
            SpaceDimension=2,
            Lengths=[1.0, 1.0],
            NumberOfElements=[4, 4],
            FiniteElementFamily="H1",
            FiniteElementOrder=1,
            UnknownsSize=2,
            Hypothesis="PlaneStrain")
        self.assertIsNotNone(problem)

    def test_grid_validation_errors(self):
        # Lengths can only be used in 2D
        with self.assertRaises(RuntimeError):
            build_grid_problem(SpaceDimension=1, Length=1.0,
                               NumberOfElement=4)
        # the space dimension must be 1 or 2
        with self.assertRaises(RuntimeError):
            build_grid_problem(SpaceDimension=3, Lengths=[1.0, 1.0, 1.0],
                               NumberOfElements=[1, 1, 1])
        # the lengths must be positive
        with self.assertRaises(RuntimeError):
            build_grid_problem(Lengths=[0.0, 1.0])
        # the number of elements must be greater than 1... greater than 0
        with self.assertRaises(RuntimeError):
            build_grid_problem(NumberOfElements=[0, 4])
        # MeshFileName cannot be used along with MeshGenerator
        with self.assertRaises(RuntimeError):
            build_grid_problem(MeshFileName="whatever.mesh")

    def test_uniform_dirichlet_boundary_condition(self):
        problem = build_grid_problem()
        fed = problem.getFiniteElementDiscretization()
        self.assertIsInstance(fed, mfem_mgis.FiniteElementDiscretization)
        # zero valued boundary condition, selected by name
        bc = mfem_mgis.UniformDirichletBoundaryCondition(fed, "left", 0)
        problem.addBoundaryCondition(bc)
        # boundary condition with a loading evolution
        bc = mfem_mgis.UniformDirichletBoundaryCondition(
            fed, "top", 1, lambda t: 0.1 * t)
        problem.addBoundaryCondition(bc)
        # unknown boundaries raise
        with self.assertRaises(RuntimeError):
            mfem_mgis.UniformDirichletBoundaryCondition(fed, "nope", 0)

    def test_imposed_pressure_boundary_condition(self):
        problem = build_grid_problem()
        fed = problem.getFiniteElementDiscretization()
        bc = mfem_mgis.UniformImposedPressureBoundaryCondition(
            fed, "right", lambda t: 1.0)
        problem.addBoundaryCondition(bc)
        with self.assertRaises(RuntimeError):
            mfem_mgis.UniformImposedPressureBoundaryCondition(
                fed, "nope", lambda t: 1.0)

    def test_add_behaviour_integrator_errors(self):
        problem = build_grid_problem()
        # the library does not exist
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator("Mechanics", "beam",
                                           "libNoSuchBehaviour.so",
                                           "NoSuchBehaviour")

    def test_get_material_errors(self):
        problem = build_grid_problem()
        # no behaviour integrator has been added
        with self.assertRaises(RuntimeError):
            problem.getMaterial("beam", 0)


if __name__ == "__main__":
    unittest.main()