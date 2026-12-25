"""Tests of the python bindings of the `NonLinearEvolutionProblem` class.

Building a real problem requires a mesh file or a mesh generator, which is
out of scope for these unit tests. They therefore check that the constructors
and methods are exposed and that the error handling works as expected. The
functional tests of the extended API live in `test_extended_api.py`.
"""

import unittest

import mfem_mgis


class NonLinearEvolutionProblemTest(unittest.TestCase):
    def test_class_is_exposed(self):
        self.assertTrue(hasattr(mfem_mgis, "NonLinearEvolutionProblem"))

    def test_constructor_dict_form_reports_missing_hypothesis(self):
        # the Hypothesis parameter is required, so an empty dictionary is invalid
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.NonLinearEvolutionProblem({})
        self.assertIn("Hypothesis", str(cm.exception))

    def test_constructor_kwargs_form(self):
        # keyword arguments are converted to Parameters; with a valid
        # Hypothesis but no mesh, the constructor raises
        with self.assertRaises(RuntimeError):
            mfem_mgis.NonLinearEvolutionProblem(Hypothesis="PlaneStrain")

    def test_constructor_with_context(self):
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            mfem_mgis.NonLinearEvolutionProblem(ctx, {})

    def test_parameter_taking_methods_are_exposed(self):
        cls = mfem_mgis.NonLinearEvolutionProblem
        for name in (
            "setSolverParameters",
            "addUniformDirichletBoundaryCondition",
            "getMaterialIdentifier",
            "getBoundaryIdentifier",
            "getMaterialsIdentifiers",
            "getBoundariesIdentifiers",
            "getNumberOfBehaviourIntegrators",
            "addBehaviourIntegrator",
            "addPostProcessing",
            "solve",
            "update",
            "executePostProcessings",
            "executeInitialPostProcessings",
        ):
            self.assertTrue(hasattr(cls, name), f"missing method: {name}")

    def test_object_taking_methods_are_exposed(self):
        # the boundary conditions must be built from python objects, because
        # the loading evolutions cannot be passed through the parameters
        cls = mfem_mgis.NonLinearEvolutionProblem
        self.assertTrue(hasattr(cls, "addBoundaryCondition"))
        self.assertTrue(hasattr(cls, "getMaterial"))
        self.assertTrue(hasattr(cls, "getFiniteElementDiscretization"))
        self.assertTrue(hasattr(cls, "getUnknowns"))
        self.assertTrue(hasattr(cls, "setPredictionPolicy"))

    def test_prediction_policy_is_exposed(self):
        self.assertTrue(hasattr(mfem_mgis, "PredictionPolicy"))
        self.assertTrue(hasattr(mfem_mgis, "PredictionStrategy"))
        self.assertTrue(hasattr(mfem_mgis, "PredictionOperator"))
        self.assertTrue(hasattr(mfem_mgis, "IntegrationOperator"))
        policy = mfem_mgis.PredictionPolicy()
        self.assertEqual(
            policy.strategy,
            mfem_mgis.PredictionStrategy.DEFAULT_PREDICTION)
        policy.strategy = (
            mfem_mgis.PredictionStrategy.BEGINNING_OF_TIME_STEP_PREDICTION)
        self.assertEqual(
            policy.strategy,
            mfem_mgis.PredictionStrategy.BEGINNING_OF_TIME_STEP_PREDICTION)

    def test_other_object_taking_methods_are_not_exposed(self):
        cls = mfem_mgis.NonLinearEvolutionProblem
        for name in (
            "setEliminationLinearSolver",
            "addAdditionalConvergenceCriterion",
            "setMaterialsNames",
            "setBoundariesNames",
        ):
            self.assertFalse(hasattr(cls, name), f"unexpected method: {name}")
        # the name-taking overload of setLinearSolver is exposed
        self.assertTrue(hasattr(cls, "setLinearSolver"))


if __name__ == "__main__":
    unittest.main()