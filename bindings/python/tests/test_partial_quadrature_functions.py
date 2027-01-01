"""Tests of the partial quadrature functions.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable and the directory containing the meshes by the ``MESHES_DIRECTORY``
one. The tests are skipped if one of them is not set.
"""

import gc
import os
import re
import tempfile
import unittest
import weakref

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")
MESHES = os.environ.get("MESHES_DIRECTORY")


def build_problem():
    """Return a problem defined on a mesh made of two materials."""
    problem = mfem_mgis.NonLinearEvolutionProblem(
        MeshFileName=os.path.join(MESHES, "unit_tests", "cube_2mat_per.mesh"),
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


def read_fields(directory):
    """Return the names of the fields and the number of cells of a cycle."""
    fields, cells = set(), 0
    for root, _, names in os.walk(directory):
        for name in names:
            with open(os.path.join(root, name), "rb") as f:
                content = f.read()
            if name.endswith(".pvtu"):
                point_data = content.split(b"<PPointData")[1]
                point_data = point_data.split(b"</PPointData>")[0]
                fields |= {n.decode() for n in
                           re.findall(rb'Name="([^"]+)"', point_data)}
            elif name.endswith(".vtu"):
                cells += int(re.search(rb'NumberOfCells="(\d+)"',
                                       content).group(1))
    return fields, cells


@unittest.skipUnless(LIBRARY and MESHES,
                     "BEHAVIOUR_LIBRARY or MESHES_DIRECTORY is not set")
class PartialQuadratureFunctionsTest(unittest.TestCase):
    def test_values_are_shared(self):
        problem = build_problem()
        values = get_gradients(problem, 1).asNumpy()
        values[:, 0] = 1.25
        # another function built on the same state
        self.assertTrue(
            (get_gradients(problem, 1).asNumpy()[:, 0] == 1.25).all())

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
        values = gradients.asNumpy()
        values[:] = 1.0
        self.assertTrue((gradients.asNumpy() == 1.0).all())
        # overload taking a context: the material is the second argument
        def build_with_context():
            problem = build_problem()
            material = problem.getMaterial(1, 0)
            return weakref.ref(material), mfem_mgis.getGradient(
                mfem_mgis.Context(), material, "DeformationGradient")

        material_ref, gradients = build_with_context()
        gc.collect()
        self.assertIsNotNone(material_ref())
        gradients.asNumpy()[:] = 1.0
        self.assertEqual(gradients.n_components, 9)

    def test_export_on_materials(self):
        problem = build_problem()
        f1, f2 = (get_gradients(problem, i) for i in (1, 2))
        for method in ("AveragingAtNodes", "L2Projection"):
            with self.subTest(method=method), \
                 tempfile.TemporaryDirectory() as tmp_dir:
                n = {}
                for key, functions in (("1", [f1]), ("2", [f2]),
                                       ("both", (f1, f2))):
                    output = os.path.join(tmp_dir, key)
                    mfem_mgis.exportToVTK(functions, OutputDirectory=output,
                                          Method=method)
                    fields, n[key] = read_fields(output)
                    self.assertEqual(fields, {"DeformationGradient"})
                self.assertGreater(n["1"], 0)
                self.assertGreater(n["2"], 0)
                self.assertEqual(n["both"], n["1"] + n["2"])

    def test_export_of_incompatible_functions(self):
        problem = build_problem()
        f1 = get_gradients(problem, 1)
        f2 = mfem_mgis.getThermodynamicForce(problem.getMaterial(2, 0),
                                             "FirstPiolaKirchhoffStress")
        for method in ("AveragingAtNodes", "L2Projection"):
            with self.subTest(method=method), \
                 tempfile.TemporaryDirectory() as tmp_dir:
                output = os.path.join(tmp_dir, "output")
                # same name on the same material
                with self.assertRaisesRegex(RuntimeError, "several functions"):
                    mfem_mgis.exportToVTK(
                        [f1, get_gradients(problem, 1)],
                        OutputDirectory=output, Method=method)
                # fields defined on distinct materials
                with self.assertRaisesRegex(RuntimeError, "not defined on"):
                    mfem_mgis.exportToVTK([f1, f2], OutputDirectory=output,
                                          Method=method)

    def test_export_parameters(self):
        f = get_gradients(build_problem(), 1)
        with tempfile.TemporaryDirectory() as tmp_dir:
            output = os.path.join(tmp_dir, "output")
            with self.assertRaisesRegex(RuntimeError, "Tme"):
                mfem_mgis.exportToVTK([f], OutputDirectory=output, Tme=1.0)
            with self.assertRaisesRegex(RuntimeError, "'Time' and 'Cycle'"):
                mfem_mgis.exportToVTK([f], OutputDirectory=output, Append=True)

    def test_export_does_not_remove_files(self):
        f = get_gradients(build_problem(), 1)
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = os.path.join(tmp_dir, "results.txt")
            with open(path, "w") as results:
                results.write("results")
            for cycle in (0, 1):
                mfem_mgis.exportToVTK([f], OutputDirectory=tmp_dir, Cycle=cycle)
            self.assertTrue(os.path.exists(path))
            # the collection only refers to the last call
            pvd = os.path.join(tmp_dir, os.path.basename(tmp_dir) + ".pvd")
            with open(pvd) as collection:
                self.assertEqual(collection.read().count("<DataSet"), 1)

    @unittest.skipIf(hasattr(os, "geteuid") and os.geteuid() == 0,
                     "the permissions are not checked for the root user")
    def test_export_failure(self):
        f = get_gradients(build_problem(), 1)
        with tempfile.TemporaryDirectory() as tmp_dir:
            os.chmod(tmp_dir, 0o500)
            with self.assertRaisesRegex(RuntimeError, "unable to write"):
                mfem_mgis.exportToVTK(
                    [f], OutputDirectory=os.path.join(tmp_dir, "output"))


if __name__ == "__main__":
    unittest.main()