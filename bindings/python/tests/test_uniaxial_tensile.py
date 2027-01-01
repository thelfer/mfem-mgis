"""Reproduction of the uniaxial tensile test with python.

This reproduces the C++ test ``UniaxialTensileTest`` for the
``SaintVenantKirchhoffElasticity`` behaviour: the mesh is built with the
Cartesian mesh generator instead of being read from a file, the boundary
conditions are added with ``addBoundaryCondition``, the temperature is set
on the material states with the functions of the ``mgis.behaviour`` module
and the time loop is driven by ``Simulation``. At the end of the
simulation, the Cauchy stress is computed with the functions exposed from
``MechanicalPostProcessings.hxx``, which also accept a behaviour
integrator, the gradients, thermodynamic forces and internal state
variables of the material, exposed from ``Material.hxx``, are checked
through numpy, the names held by the partial quadrature functions are
checked, the post-processings registered with ``addPostProcessing`` are
executed by the simulation and the Cauchy stress is exported to VTK.

The behaviour library is given by the ``BEHAVIOUR_LIBRARY`` environment
variable; the test is skipped if it is not set.
"""

import os
import shutil
import tempfile
import unittest

import numpy as np

import mgis.behaviour

import mfem_mgis

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")


@unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
class UniaxialTensileTest(unittest.TestCase):
    def test_uniaxial_tensile(self):
        # the mesh is generated, not read: a unit cube [0,1]^3 made of a
        # single hexahedron, like tests/mesh/cube.mesh. The generator names the
        # material and the boundaries so that they can be referred to by
        # their default names: the boundaries of MFEM's MakeCartesian3D are
        # 1 bottom, 2 front, 3 right, 4 rear, 5 left and 6 top.
        problem = mfem_mgis.NonLinearEvolutionProblem({
            "MeshGenerator": {"CartesianMesh": {
                "SpaceDimension": 3,
                "Lengths": [1.0, 1.0, 1.0],
                "CenterPosition": [0.5, 0.5, 0.5],
                "NumberOfElements": [1, 1, 1],
                "Material": "Cube"}},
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
        self.assertEqual(identifiers[0].identifier, 0)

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

        # symmetry planes and imposed axial displacement: left is the
        # x-minimum face, front the y-minimum face, bottom the z-minimum
        # face and right the x-maximum face
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "left", "Component": 0})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "front", "Component": 1})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "bottom", "Component": 2})
        problem.addBoundaryCondition(
            "UniformDirichlet",
            {"Boundary": "right", "Component": 0, "LoadingEvolution": "axial"})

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

        # post-processings: the mean thermodynamic forces and the resultant
        # force on the right face are written at each time step by the
        # simulation. The keyword-argument form is used for the second one
        tmp_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp_dir)
        mean_stress_file = os.path.join(tmp_dir, "mean_stress")
        force_file = os.path.join(tmp_dir, "force")
        problem.addPostProcessing(
            "MeanThermodynamicForces", {"OutputFileName": mean_stress_file})
        problem.addPostProcessing("ComputeResultantForceOnBoundary",
                                  Boundary="right",
                                  OutputFileName=force_file)
        # the integration points results are mapped onto the nodes of the
        # mesh through a continuous L2 projection at each time step
        projected_strain = os.path.join(tmp_dir, "projected_strain")
        problem.addPostProcessing(
            "ParaviewExportIntegrationPointResultsAtNodes",
            {"OutputFileName": projected_strain,
             "Method": "L2Projection",
             "Results": "DeformationGradient"})
        # an unregistered name and a missing parameter are reported cleanly
        with self.assertRaises(RuntimeError):
            problem.addPostProcessing("NoSuchPostProcessing", {})
        with self.assertRaises(RuntimeError):
            problem.addPostProcessing("MeanThermodynamicForces", {})

        # 10 time steps over [0, 1]
        simulation = mfem_mgis.Simulation(problem,
                                          [i / 10.0 for i in range(11)])
        status, _ = simulation.run()
        self.assertEqual(status, mfem_mgis.ExitStatus.success)
        self.assertTrue(os.path.isdir(projected_strain))

        # the Cauchy stress at the end of the simulation is computed with the
        # functions of the MechanicalPostProcessings header: the returned
        # values are handled through numpy arrays. bts and ets are aliases
        # for the time step stages
        self.assertEqual(mfem_mgis.bts,
                         mfem_mgis.TimeStepStage.BEGINNING_OF_TIME_STEP)
        self.assertEqual(mfem_mgis.ets,
                         mfem_mgis.TimeStepStage.END_OF_TIME_STEP)
        ets = mfem_mgis.ets
        stress = mfem_mgis.computeCauchyStress(material, ets)
        self.assertEqual(stress.n_components, 6)
        values = stress.asNumpy()
        self.assertEqual(values.shape[1], 6)
        self.assertGreater(values.shape[0], 0)
        self.assertTrue((values == values).all())  # no NaN
        # the stress state is uniform and uniaxial. The axial component of the
        # second Piola-Kirchhoff stress is given by the Hooke law and the
        # Green-Lagrange strain
        young, nu, stretch = 70e9, 0.34, 1.019
        egl = (stretch * stretch - 1) / 2
        expected = stretch * young * egl / (1 - 2 * nu * egl)
        self.assertTrue((abs(values[:, 0] - expected) < 1e-6 * expected).all())
        self.assertTrue((abs(values[:, 1:]) < 1e-6 * expected).all())
        von_mises = mfem_mgis.computeVonMisesEquivalentStress(material, ets)
        # the values of a function with a single component are stored in a
        # one-dimensional array
        self.assertEqual(von_mises.asNumpy().ndim, 1)
        self.assertTrue((von_mises.asNumpy() >= 0.0).all())
        eigen_stresses = mfem_mgis.computeEigenStresses(material, ets)
        self.assertEqual(eigen_stresses.asNumpy().shape[1], 3)
        first_eigen_stress = mfem_mgis.computeFirstEigenStress(material, ets)
        self.assertEqual(first_eigen_stress.asNumpy().ndim, 1)

        # the post-processings wrote their time series: the mean
        # thermodynamic force is the first Piola-Kirchhoff stress, whose axial
        # component is P = stretch*E*E_gl, and the resultant force on the
        # right face, whose area is one, is equal to it. The files hold six
        # significant digits
        expected_pk1 = stretch * young * egl
        for path in (mean_stress_file, force_file):
            with open(path) as f:
                rows = [r.split() for r in f if not r.startswith("#")]
            self.assertEqual(len(rows), 10)
            self.assertEqual(float(rows[0][0]), 0.1)
            self.assertEqual(float(rows[-1][0]), 1.0)
            self.assertTrue(abs(float(rows[-1][1]) - expected_pk1) <
                            1e-5 * expected_pk1)

        # gradients, thermodynamic forces and internal state variables are
        # exposed as partial quadrature functions: the state defaults to the
        # end of the time step. The name held by the returned function is the
        # name of the variable it holds
        gradient = mfem_mgis.getGradient(material, "DeformationGradient")
        self.assertGreater(gradient.n_components, 0)
        self.assertEqual(gradient.asNumpy().shape[1],
                         gradient.n_components)
        self.assertEqual(gradient.getName(), "DeformationGradient")
        force = mfem_mgis.getThermodynamicForce(
            material, "FirstPiolaKirchhoffStress")
        self.assertGreater(force.n_components, 0)
        self.assertEqual(force.asNumpy().shape[1], force.n_components)
        self.assertEqual(force.getName(), "FirstPiolaKirchhoffStress")
        isv = mfem_mgis.getInternalStateVariable(material, "EquivalentStrain")
        self.assertEqual(isv.n_components, 1)
        self.assertTrue((isv.asNumpy() >= 0.0).all())
        self.assertEqual(isv.getName(), "EquivalentStrain")
        # an unknown name is reported cleanly
        with self.assertRaises(RuntimeError):
            mfem_mgis.getGradient(material, "NoSuchGradient")
        # a function whose name is not a valid identifier cannot be named
        with self.assertRaises(RuntimeError):
            von_mises.setName("invalid name")
        # the material can be retrieved from the behaviour integrator
        # identifier returned by addBehaviourIntegrator: both routes give
        # the same material
        material_by_id = problem.getMaterial(identifiers[0])
        gradient_by_id = mfem_mgis.getGradient(material_by_id,
                                               "DeformationGradient")
        self.assertTrue(
            (gradient_by_id.asNumpy() == gradient.asNumpy()).all())

        # the functions also accept a behaviour integrator: the material is
        # resolved from it
        bi = problem.getBehaviourIntegrator(identifiers[0])
        # the state defaults to the end of the time step
        bi_stress = mfem_mgis.computeCauchyStress(bi)
        self.assertTrue((bi_stress.asNumpy() == values).all())
        bi_gradient = mfem_mgis.getGradient(bi, "DeformationGradient")
        self.assertEqual(bi_gradient.asNumpy().shape[1],
                         bi_gradient.n_components)
        self.assertEqual(bi_gradient.getName(), "DeformationGradient")

        # the computed quantities are named after the function computing them
        # and a named function can be renamed
        self.assertEqual(stress.getName(), "CauchyStress")
        self.assertEqual(von_mises.getName(), "VonMisesEquivalentStress")
        stress.setName("OtherName")
        self.assertEqual(stress.getName(), "OtherName")

        # the export to VTK is driven by the names held by the functions.
        # MFEM writes the collection in the directory given by the
        # OutputDirectory parameter
        with tempfile.TemporaryDirectory() as tmp_dir:
            # the OutputDirectory parameter is required
            with self.assertRaises(RuntimeError):
                mfem_mgis.exportToVTK([stress])
            # the L2 projection strategy: the linear solver can be selected
            # and its parameters driven
            output = os.path.join(tmp_dir, "CauchyStressOutput")
            mfem_mgis.exportToVTK(
                [stress, von_mises], OutputDirectory=output,
                Method="L2Projection",
                LinearSolver="CGSolver",
                LinearSolverParameters={
                    "RelativeTolerance": 1e-12,
                    "AbsoluteTolerance": 0.0,
                    "MaximumNumberOfIterations": 1000},
                Time=1.0)
            # the AveragingAtNodes strategy interpolates the functions at the
            # nodes of each element, like
            # ParaviewExportIntegrationPointResultsAtNodes
            output = os.path.join(tmp_dir, "GradientOutput")
            mfem_mgis.exportToVTK([gradient], OutputDirectory=output,
                                  Method="AveragingAtNodes")
            # with Append, the exported cycle is appended to the existing
            # collection and MFEM's condition on the cycles is verified
            # cleanly: the cycle to be saved shall be larger than the
            # existing ones
            output = os.path.join(tmp_dir, "AppendOutput")
            mfem_mgis.exportToVTK([gradient], OutputDirectory=output,
                                  Cycle=0, Time=0.0)
            mfem_mgis.exportToVTK([gradient], OutputDirectory=output,
                                  Cycle=1, Time=0.5, Append=True)
            with open(os.path.join(output, "AppendOutput.pvd")) as pvd_file:
                n_data_sets = sum(1 for line in pvd_file
                                  if "DataSet" in line)
            self.assertEqual(n_data_sets, 2)
            with self.assertRaises(RuntimeError):
                mfem_mgis.exportToVTK([gradient], OutputDirectory=output,
                                      Cycle=0, Time=1.0, Append=True)
            # an unknown strategy is rejected
            with self.assertRaises(RuntimeError):
                mfem_mgis.exportToVTK(
                    [stress], OutputDirectory=os.path.join(tmp_dir, "Unknown"),
                    Method="NoSuchMethod")
            pvd_files = [
                os.path.join(root, name)
                for root, _, names in os.walk(tmp_dir)
                for name in names
                if name.endswith(".pvd")
            ]
            self.assertEqual(len(pvd_files), 3)


@unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
class OrthotropicMaterialTest(unittest.TestCase):
    """Uniaxial tensile tests along the y axis of an orthotropic cube, for
    several orientations of the material."""

    # moduli along the three directions of orthotropy, see
    # tests/mfront/OrthotropicElasticity.mfront
    MODULI = (7.8e10, 2.64233e11, 3.32e11)

    def build_problem(self):
        problem = mfem_mgis.NonLinearEvolutionProblem({
            "MeshGenerator": {"CartesianMesh": {
                "SpaceDimension": 3,
                "Lengths": [1.0, 1.0, 1.0],
                "CenterPosition": [0.5, 0.5, 0.5],
                "NumberOfElements": [1, 1, 1],
                "Material": "Cube"}},
            "UnknownsSize": 3,
            "Hypothesis": "Tridimensional"})
        problem.addBehaviourIntegrator("Mechanics", {
            "Material": "Cube",
            "Library": LIBRARY,
            "Behaviour": "OrthotropicElasticity"})
        material = problem.getMaterial("Cube", 0)
        for state in (material.s0, material.s1):
            mgis.behaviour.setExternalStateVariable(
                state, "Temperature", 293.15)
        problem.setLinearSolver("UMFPackSolver", {})
        problem.setSolverParameters(
            RelativeTolerance=1e-10, AbsoluteTolerance=1e-3)
        for boundary, component in (("left", 0), ("front", 1), ("bottom", 2)):
            problem.addBoundaryCondition(
                "UniformDirichlet", Boundary=boundary, Component=component)
        # the loading evolution is described by a dictionary
        problem.addBoundaryCondition(
            "UniformDirichlet", Boundary="rear", Component=1,
            LoadingEvolution={"Formula": "1e-3 * t"})
        return problem, material

    def test_directions_of_orthotropy(self):
        # the columns of the matrix are the directions of orthotropy: the
        # modulus is the one of the direction parallel to the y axis
        for matrix, modulus in (
                (np.eye(3), self.MODULI[1]),
                ([[0, -1, 0], [1, 0, 0], [0, 0, 1]], self.MODULI[0]),
                ([[1, 0, 0], [0, 0, 1], [0, -1, 0]], self.MODULI[2])):
            with self.subTest(modulus=modulus):
                problem, material = self.build_problem()
                material.setRotationMatrix(matrix)
                problem.solve(0.0, 1.0)
                stress = mfem_mgis.computeStressInGlobalFrame(
                    material).asNumpy()
                expected = np.zeros(6)
                expected[1] = 1e-3 * modulus
                self.assertTrue(np.allclose(stress, expected, atol=1.0))

    def test_unset_rotation_matrix(self):
        problem, _ = self.build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.solve(0.0, 1.0)
        self.assertIn("rotation matrix", str(cm.exception))

    def test_invalid_rotation_matrix(self):
        problem, material = self.build_problem()
        for matrix in (np.eye(2), np.zeros(9), 1.0):
            with self.assertRaises(ValueError):
                material.setRotationMatrix(matrix)


if __name__ == "__main__":
    unittest.main()
