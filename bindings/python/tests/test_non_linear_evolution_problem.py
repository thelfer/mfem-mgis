"""Tests of the python bindings of the `NonLinearEvolutionProblem` class.

Only the constructor and the parameter-taking methods can be exercised here:
building a real problem requires a mesh file, which is out of scope for these
unit tests. They therefore check that the constructors and methods are
exposed and that the error handling works as expected.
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
        ):
            self.assertTrue(hasattr(cls, name), f"missing method: {name}")

    def test_object_taking_methods_are_not_exposed(self):
        # addBoundaryCondition takes a boundary condition object and must not
        # be exposed
        cls = mfem_mgis.NonLinearEvolutionProblem
        self.assertFalse(hasattr(cls, "addBoundaryCondition"))


if __name__ == "__main__":
    unittest.main()