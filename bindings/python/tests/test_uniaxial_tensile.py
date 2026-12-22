"""Reproduction of the uniaxial tensile test with python.

This reproduces the C++ test ``UniaxialTensileTest`` for the
``SaintVenantKirchhoffElasticity`` behaviour: the mesh is built with the
Cartesian mesh generator instead of being read from a file, the boundary
conditions are added with ``addBoundaryCondition``, the temperature is set
on the material states with the functions of the ``mgis.behaviour`` module
and the time loop is driven by ``Simulation``. At the end of the
simulation, the Cauchy stress is computed with the functions exposed from
``MechanicalPostProcessings.hxx`` and the gradients, thermodynamic forces
and internal state variables of the material, exposed from
``Material.hxx``, are checked through numpy.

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

        # symmetry planes and imposed axial displacement: left is the
        # x-minimum face, bottom the y-minimum face, front the z-minimum
        # face and right the x-maximum face
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "left", "Component": 0})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "bottom", "Component": 1})
        problem.addBoundaryCondition("UniformDirichlet",
                                     {"Boundary": "front", "Component": 2})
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

        # 10 time steps over [0, 1]
        simulation = mfem_mgis.Simulation(problem,
                                          [i / 10.0 for i in range(11)])
        status, _ = simulation.run()
        self.assertEqual(status, mfem_mgis.ExitStatus.success)

        # the Cauchy stress at the end of the simulation is computed with the
        # functions of the MechanicalPostProcessings header: the returned
        # values are handled through numpy arrays
        ets = mfem_mgis.TimeStepStage.END_OF_TIME_STEP
        stress = mfem_mgis.computeCauchyStress(material, ets)
        self.assertEqual(stress.n_components, 6)
        values = stress.get_values()
        self.assertEqual(values.shape[1], 6)
        self.assertGreater(values.shape[0], 0)
        self.assertTrue((values == values).all())  # no NaN
        # the net axial displacement is tensile: the axial stress is positive
        self.assertTrue((values[:, 0] > 0.0).all())
        von_mises = mfem_mgis.computeVonMisesEquivalentStress(material, ets)
        self.assertEqual(von_mises.get_values().shape[1], 1)
        self.assertTrue((von_mises.get_values() >= 0.0).all())
        eigen_stresses = mfem_mgis.computeEigenStresses(material, ets)
        self.assertEqual(eigen_stresses.get_values().shape[1], 3)
        first_eigen_stress = mfem_mgis.computeFirstEigenStress(material, ets)
        self.assertEqual(first_eigen_stress.get_values().shape[1], 1)

        # gradients, thermodynamic forces and internal state variables are
        # exposed as partial quadrature functions: the state defaults to the
        # end of the time step
        gradient = mfem_mgis.getGradient(material, "DeformationGradient")
        self.assertGreater(gradient.n_components, 0)
        self.assertEqual(gradient.get_values().shape[1],
                         gradient.n_components)
        force = mfem_mgis.getThermodynamicForce(
            material, "FirstPiolaKirchhoffStress")
        self.assertGreater(force.n_components, 0)
        self.assertEqual(force.get_values().shape[1], force.n_components)
        isv = mfem_mgis.getInternalStateVariable(material, "EquivalentStrain")
        self.assertEqual(isv.n_components, 1)
        self.assertTrue((isv.get_values() >= 0.0).all())
        # an unknown name is reported cleanly
        with self.assertRaises(RuntimeError):
            mfem_mgis.getGradient(material, "NoSuchGradient")


if __name__ == "__main__":
    unittest.main()