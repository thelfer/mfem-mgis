"""Tests of the partial quadrature functions.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable and the directory containing the meshes by the ``MESHES_DIRECTORY``
one. The tests are skipped if one of them is not set.
"""

import gc
import os
import unittest
import weakref

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")
MESHES = os.environ.get("MESHES_DIRECTORY")


def build_problem():
    """Return a problem defined on a mesh made of two materials."""
    problem = mfem_mgis.NonLinearEvolutionProblem(
        MeshFileName=os.path.join(MESHES, "cube_2mat_per.mesh"),
        FiniteElementFamily="H1", FiniteElementOrder=1,
        UnknownsSize=3, Hypothesis="Tridimensional")
    for material in (1, 2):
        problem.addBehaviourIntegrator(
            "Mechanics", Material=material, Library=LIBRARY,
            Behaviour="SaintVenantKirchhoffElasticity")
    return problem


def get_gradients(problem, material):
    m = problem.getMaterial(material, 0)
    return mfem_mgis.getGradient(m, "DeformationGradient")


@unittest.skipUnless(LIBRARY and MESHES,
                     "BEHAVIOUR_LIBRARY or MESHES_DIRECTORY is not set")
class PartialQuadratureFunctionsTest(unittest.TestCase):
    def test_values_are_shared(self):
        problem = build_problem()
        values = get_gradients(problem, 1).get_values()
        values[:, 0] = 1.25
        # another function built on the same state
        self.assertTrue(
            (get_gradients(problem, 1).get_values()[:, 0] == 1.25).all())

    def test_lifetime(self):
        # the problem and the material are not referenced by the caller: the
        # returned function keeps the material alive, through the python
        # wrapper of the material, which holds the problem alive
        def build():
            problem = build_problem()
            material = problem.getMaterial(1, 0)
            return weakref.ref(material), mfem_mgis.getGradient(
                material, "DeformationGradient")

        material_ref, gradients = build()
        gc.collect()
        self.assertIsNotNone(material_ref())
        # the values borrowed by the function are still valid
        values = gradients.get_values()
        values[:] = 1.0
        self.assertTrue((gradients.get_values() == 1.0).all())
        # overload taking a context: the material is the second argument
        def build_with_context():
            problem = build_problem()
            material = problem.getMaterial(1, 0)
            return weakref.ref(material), mfem_mgis.getGradient(
                mfem_mgis.Context(), material, "DeformationGradient")

        material_ref, gradients = build_with_context()
        gc.collect()
        self.assertIsNotNone(material_ref())
        gradients.get_values()[:] = 1.0
        self.assertEqual(gradients.n_components, 9)


if __name__ == "__main__":
    unittest.main()