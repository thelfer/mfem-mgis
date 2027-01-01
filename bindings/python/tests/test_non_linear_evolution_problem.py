"""Tests of the python bindings of the `NonLinearEvolutionProblem` class.

Some tests require a real problem, which is built from a mesh file of the C++
test suite. Running a resolution requires a complete physical setup (materials
and behaviours), which is out of scope for these unit tests: they check that
the constructors and methods are exposed and that the error handling works as
expected.
"""

import gc
import os
import unittest
from pathlib import Path

import numpy as np

import mfem_mgis

CUBE_MESH = str(Path(__file__).resolve().parents[3] / "tests" / "mesh" / "cube.mesh")


def mesh_parameters():
    """Return the parameters of the mesh: a uniform 30 x 30 grid of
    quadrilaterals on the unit square [0, 1]^2, like tests/mesh/cube2d.msh.
    The generator names the material and the boundaries: in 2D the
    boundaries are 1 bottom, 2 right, 3 top and 4 left."""
    return {"MeshGenerator": {"CartesianMesh": {
        "SpaceDimension": 2,
        "Lengths": [1.0, 1.0],
        "CenterPosition": [0.5, 0.5],
        "NumberOfElements": [30, 30],
        "Material": "Square"}}}


def build_problem():
    return mfem_mgis.NonLinearEvolutionProblem(
        **mesh_parameters(), Hypothesis="PlaneStrain", UnknownsSize=2)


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

    def test_constructor_with_context_and_kwargs(self):
        ctx = mfem_mgis.Context()
        problem = mfem_mgis.NonLinearEvolutionProblem(
            ctx, **mesh_parameters(), Hypothesis="PlaneStrain",
            UnknownsSize=2)
        self.assertEqual(problem.getMaterialsIdentifiers(1), [1])

    def test_missing_checkpoint_file(self):
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.NonLinearEvolutionProblem({
                "MeshFileName": "missing-checkpoint", "Parallel": True,
                "MeshReadMode": "Restart", "UnknownsSize": 3,
                "Hypothesis": "Tridimensional"})
        self.assertIn("missing-checkpoint", str(cm.exception))

    def test_constructor_with_manager_and_kwargs(self):
        manager = mfem_mgis.PhysicalSystem(
            **mesh_parameters()).getFiniteElementSpacesManager()
        for args in ((), (mfem_mgis.Context(),)):
            problem = mfem_mgis.NonLinearEvolutionProblem(
                *args, manager, Hypothesis="PlaneStrain", UnknownsSize=2)
            self.assertEqual(
                problem.getUnknowns(mfem_mgis.ets).asNumpy().shape[1], 2)

    def test_missing_mesh_file(self):
        # a missing mesh file must be reported instead of aborting the process
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.NonLinearEvolutionProblem(
                MeshFileName="no-such-file.msh", Hypothesis="PlaneStrain")
        self.assertIn("no-such-file.msh", str(cm.exception))

    def test_invalid_finite_element_order(self):
        # an invalid order must be reported instead of aborting the process
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.NonLinearEvolutionProblem(
                **mesh_parameters(), Hypothesis="PlaneStrain",
                UnknownsSize=2, FiniteElementOrder=0)
        self.assertIn("invalid finite element order", str(cm.exception))

    def test_parameter_taking_methods_are_exposed(self):
        cls = mfem_mgis.NonLinearEvolutionProblem
        for name in (
            "setSolverParameters",
            "addBoundaryCondition",
            "addLoadingEvolution",
            "addBehaviourIntegrator",
            "setLinearSolver",
            "setEliminationLinearSolver",
            "solve",
            "getMaterialIdentifier",
            "getBoundaryIdentifier",
            "getMaterialsIdentifiers",
            "getBoundariesIdentifiers",
            "getNumberOfBehaviourIntegrators",
            "getBehaviourIntegrator",
            "getMaterial",
            "addPostProcessing",
            "executeInitialPostProcessings",
            "executePostProcessings",
            "setPredictionPolicy",
            "update",
            "revert",
        ):
            self.assertTrue(hasattr(cls, name), f"missing method: {name}")
        # uniform Dirichlet boundary conditions are added through
        # addBoundaryCondition: the dedicated method has been removed
        self.assertFalse(hasattr(cls, "addUniformDirichletBoundaryCondition"))

    def test_solve_reports_missing_behaviour_integrators(self):
        # the problem has no behaviour integrator: solving it must report a
        # clean error instead of aborting the process
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.solve(0.0, 1.0)
        self.assertIn("no behaviour integrator", str(cm.exception))
        # the version with context is exposed as well
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            problem.solve(ctx, 0.0, 1.0)

    def test_add_dirichlet_condition_with_invalid_component(self):
        # the unknowns have two components: 0 and 1
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addBoundaryCondition("UniformDirichlet",
                                         {"Boundary": 4, "Component": 2})
        self.assertIn("invalid component '2'", str(cm.exception))

    def test_add_boundary_condition_with_unknown_name(self):
        # an unknown boundary condition name must be reported cleanly instead
        # of aborting the process
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addBoundaryCondition("NoSuchBoundaryCondition", {})
        self.assertIn(
            "no boundary condition or multi-point constraint named "
            "'NoSuchBoundaryCondition'",
            str(cm.exception),
        )
        # the version with context is exposed as well
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            problem.addBoundaryCondition(ctx, "NoSuchBoundaryCondition", {})

    def test_add_boundary_condition_with_invalid_parameters(self):
        # the UniformDirichlet boundary condition requires the Component
        # parameter: its absence must be reported cleanly
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addBoundaryCondition("UniformDirichlet", {"Boundary": 4})
        self.assertIn("Component", str(cm.exception))

    def test_add_dirichlet_boundary_condition(self):
        # a Dirichlet boundary condition can be added by name and parameters:
        # boundary 4 and component 0 are valid for this 2D problem
        problem = build_problem()
        problem.addBoundaryCondition("UniformDirichlet", {
            "Boundary": 4,
            "Component": 0,
        })

    def test_add_loading_evolution_data(self):
        # a loading evolution of the "Data" type can be registered from a
        # dictionary mapping times to values
        problem = build_problem()
        problem.addLoadingEvolution("ramp", {
            "Data": {"Values": {"0.0": 0.0, "1.0": 1.0}}})
        # registering it a second time fails, which confirms that the first
        # registration succeeded
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("ramp", {
                "Data": {"Values": {"0.0": 0.0, "1.0": 1.0}}})
        self.assertIn("has already been registered", str(cm.exception))

    def test_add_loading_evolution_data_with_time_value_lists(self):
        # the times and the values can also be provided as two lists, which
        # is easier to build from numpy arrays: tuples and numpy arrays are
        # accepted
        problem = build_problem()
        problem.addLoadingEvolution("ramp", {
            "Data": {"Times": (0.0, 1.0), "Values": (0.0, 1.0)}})
        problem.addLoadingEvolution("pull", {
            "Data": {"Times": np.linspace(0.0, 1.0, 3),
                     "Values": np.zeros(3)}})
        # numpy scalars
        problem.addLoadingEvolution("scalars", {
            "Data": {"Times": [np.float32(0), np.int64(1)],
                     "Values": [np.float32(0), np.float64(1)]}})
        problem.setSolverParameters(
            RelativeTolerance=np.float32(1e-6),
            DiscardLinearSolverFailure=np.bool_(False))
        # the times and the values shall have the same size
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("pull2", {
                "Data": {"Times": [0.0, 1.0], "Values": [0.0]}})
        self.assertIn("same size", str(cm.exception))

    def test_signatures(self):
        # the signatures shown by `help` hold the python types
        self.assertIn("PartialQuadratureFunction",
                      mfem_mgis.computeCauchyStress.__doc__)
        for name in ("computeCauchyStress", "getGradient", "exportToVTK"):
            self.assertNotIn("mfem_mgis::PartialQuadratureFunction",
                             getattr(mfem_mgis, name).__doc__)

    def test_parameter_conversion_error_messages(self):
        # the conversion of a parameter reports the value or the key which
        # cannot be converted
        problem = build_problem()
        with self.assertRaises(TypeError) as cm:
            problem.addLoadingEvolution("ramp", {
                "Data": {"Values": {"0.0": {1, 2}}}})
        self.assertIn("key '0.0'", str(cm.exception))
        with self.assertRaises(TypeError) as cm:
            problem.addLoadingEvolution("ramp", {
                "Data": {"Times": [0.0, {1, 2}], "Values": [0.0, 1.0]}})
        self.assertIn("index 1", str(cm.exception))
        with self.assertRaises(TypeError) as cm:
            problem.addLoadingEvolution("ramp", {0.0: 1.0})
        self.assertIn("shall be strings", str(cm.exception))
        with self.assertRaises(TypeError) as cm:
            problem.setSolverParameters({"MaximumNumberOfIterations": 2**40})
        self.assertIn("key 'MaximumNumberOfIterations'", str(cm.exception))
        # the same message is reported for keyword arguments
        with self.assertRaises(TypeError) as cm:
            problem.setSolverParameters(MaximumNumberOfIterations=2**40)
        self.assertIn("key 'MaximumNumberOfIterations'", str(cm.exception))

    def test_add_loading_evolution_formula(self):
        # a loading evolution of the "Formula" type can be registered: the
        # unique entry maps the type to its parameters
        problem = build_problem()
        problem.addLoadingEvolution("pull", {"Formula": {"Formula": "2*t"}})
        # the FormulaLoadingEvolution accepts a single string: the
        # specification {"Formula": "2*t"} is a shorthand for
        # {"Formula": {"Formula": "2*t"}}
        problem.addLoadingEvolution("pull2", {"Formula": "2*t"})

    def test_prediction_policy(self):
        problem = build_problem()
        # the policy is set from the Strategy and Operator parameters
        problem.setPredictionPolicy({
            "Strategy": "BEGINNING_OF_TIME_STEP_PREDICTION",
            "Operator": "TANGENT"})
        # the keyword-argument form is exposed as well
        problem.setPredictionPolicy(
            Strategy="CONSTANT_GRADIENTS_INTEGRATION_PREDICTION",
            Operator="LAST_ITERATE_OPERATOR")
        # the version with context is exposed as well
        ctx = mfem_mgis.Context()
        problem.setPredictionPolicy(ctx, {
            "Strategy": "DEFAULT_PREDICTION", "Operator": "ELASTIC"})
        # an unknown strategy or operator is reported cleanly
        with self.assertRaises(RuntimeError) as cm:
            problem.setPredictionPolicy({"Strategy": "NoSuchStrategy",
                                         "Operator": "TANGENT"})
        self.assertIn("NoSuchStrategy", str(cm.exception))
        with self.assertRaises(RuntimeError) as cm:
            problem.setPredictionPolicy({"Strategy": "DEFAULT_PREDICTION",
                                         "Operator": "NoSuchOperator"})
        self.assertIn("NoSuchOperator", str(cm.exception))
        # both parameters are required and no other parameter is accepted
        with self.assertRaises(RuntimeError):
            problem.setPredictionPolicy({"Strategy": "TANGENT"})
        with self.assertRaises(RuntimeError):
            problem.setPredictionPolicy({})
        with self.assertRaises(RuntimeError):
            problem.setPredictionPolicy({"Strategy": "DEFAULT_PREDICTION",
                                         "Operator": "ELASTIC", "Toto": 1})

    def test_post_processings_execution(self):
        problem = build_problem()
        # no post-processing is registered: the execution is a no-op
        problem.executeInitialPostProcessings(0.0)
        problem.executePostProcessings(0.0, 1.0)
        # the versions with context are exposed as well
        ctx = mfem_mgis.Context()
        problem.executeInitialPostProcessings(ctx, 0.0)
        problem.executePostProcessings(ctx, 0.0, 1.0)

    def test_add_loading_evolution_constant(self):
        # a raw number is converted to a ConstantLoadingEvolution
        problem = build_problem()
        problem.addLoadingEvolution("pull", 5.0)
        problem.addLoadingEvolution("pull2", {"Constant": 5.0})
        # registering it a second time fails, which confirms that the first
        # registrations succeeded
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("pull", 5.0)
        self.assertIn("has already been registered", str(cm.exception))

    def test_add_loading_evolution_function(self):
        # a loading evolution can be defined by a python callable: a
        # FunctionLoadingEvolution is built internally
        problem = build_problem()
        problem.addLoadingEvolution("ramp", lambda t: 2.0 * t)
        # registering it a second time fails, which confirms that the first
        # registration succeeded
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("ramp", lambda t: 2.0 * t)
        self.assertIn("has already been registered", str(cm.exception))
        # None is turned into an empty function by pybind11, which py::arg
        # accepts by default: the empty function is rejected by the MGIS
        # error handling scheme
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("ramp2", None)
        self.assertIn("empty", str(cm.exception))
        # an argument which is neither a valid specification nor callable is
        # rejected: note that a raw number is a valid specification, since it
        # is converted to a ConstantLoadingEvolution
        with self.assertRaises(TypeError):
            problem.addLoadingEvolution("ramp3", {1, 2})

    def test_add_loading_evolution_with_unknown_type(self):
        # an unknown loading evolution type must be reported cleanly instead of
        # aborting the process
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("pull", {"Unknown": {}})
        self.assertIn("no loading evolution named 'Unknown'", str(cm.exception))
        # the version with context is exposed as well
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            problem.addLoadingEvolution(ctx, "pull", {"Unknown": {}})

    def test_add_loading_evolution_with_invalid_parameters(self):
        # the "Data" type requires the "Values" parameter
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.addLoadingEvolution("pull", {"Data": {}})
        self.assertIn("Values", str(cm.exception))

    def test_set_linear_solver_with_invalid_name(self):
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            problem.setLinearSolver("NotASolver", {})
        self.assertIn("no linear solver", str(cm.exception))
        # the version with context is exposed as well
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            problem.setLinearSolver(ctx, "NotASolver", {})

    def test_set_elimination_linear_solver_with_invalid_name(self):
        problem = build_problem()
        with self.assertRaises(RuntimeError):
            problem.setEliminationLinearSolver("NotASolver", {})

    def test_add_behaviour_integrator_with_invalid_material(self):
        problem = build_problem()
        # the material is described by an index or by a name: both forms
        # reject unknown materials
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator("bi", 999, "lib", "behaviour")
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator(
                "bi", "NoSuchMaterial", "lib", "behaviour")

    def test_add_behaviour_integrator_with_invalid_library(self):
        # the library does not exist: the loading failure is reported
        problem = build_problem()
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator(
                "bi", 1, "NoSuchLibrary", "NoSuchBehaviour")

    def test_add_behaviour_integrator_with_parameters_dictionary(self):
        problem = build_problem()
        # the Material, Library and Behaviour parameters are required
        with self.assertRaises(RuntimeError) as cm:
            problem.addBehaviourIntegrator(
                "bi", {"Library": "lib", "Behaviour": "behaviour"})
        self.assertIn("Material", str(cm.exception))
        # the type of each parameter is checked
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator(
                "bi",
                {"Material": 1, "Library": 1, "Behaviour": "behaviour"})
        # the parameters can be passed as keyword arguments
        with self.assertRaises(RuntimeError) as cm:
            problem.addBehaviourIntegrator(
                "bi", Library="lib", Behaviour="behaviour")
        self.assertIn("Material", str(cm.exception))
        # the context can be passed explicitly
        ctx = mfem_mgis.Context()
        with self.assertRaises(RuntimeError):
            problem.addBehaviourIntegrator(
                ctx, "bi",
                {"Material": 999, "Library": "lib", "Behaviour": "behaviour"})

    def test_behaviour_integrator_and_material_getters(self):
        problem = build_problem()
        # the material is unknown: both getters raise
        with self.assertRaises(RuntimeError):
            problem.getBehaviourIntegrator(999, 0)
        with self.assertRaises(RuntimeError):
            problem.getMaterial(999, 0)
        # the material exists but no behaviour integrator is assigned to it
        with self.assertRaises(RuntimeError):
            problem.getBehaviourIntegrator(1, 0)
        with self.assertRaises(RuntimeError):
            problem.getMaterial(1, 0)
        # identifiers that refer to nothing raise as well
        with self.assertRaises(RuntimeError):
            problem.getBehaviourIntegrator(
                mfem_mgis.BehaviourIntegratorIdentifier(999, 0))
        with self.assertRaises(RuntimeError):
            problem.getBehaviourIntegrator(
                mfem_mgis.BehaviourIntegratorIdentifier(1, 42))
        with self.assertRaises(RuntimeError):
            problem.getMaterial(
                mfem_mgis.BehaviourIntegratorIdentifier(999, 0))
        with self.assertRaises(RuntimeError):
            problem.getMaterial(
                mfem_mgis.BehaviourIntegratorIdentifier(1, 42))


class UnknownsFunctionTest(unittest.TestCase):
    def build(self, **params):
        p = {**mesh_parameters(), "Hypothesis": "PlaneStrain",
             "UnknownsSize": 2}
        p.update(params)
        return mfem_mgis.NonLinearEvolutionProblem(p)

    def test_class_is_exposed(self):
        self.assertTrue(hasattr(mfem_mgis, "UnknownsFunction"))
        problem = self.build()
        self.assertIsInstance(problem.getUnknowns(mfem_mgis.ets),
                              mfem_mgis.UnknownsFunction)

    def test_values_are_shared(self):
        # the numpy array returned by `asNumpy` shares its memory with the
        # problem: modifying it modifies the unknowns
        problem = self.build()
        values = problem.getUnknowns(mfem_mgis.ets).asNumpy()
        values[:] = 1.25
        self.assertTrue(
            (problem.getUnknowns(mfem_mgis.ets).asNumpy() == 1.25).all())
        # `setUnknowns` sets the unknowns as before
        problem.setUnknowns(mfem_mgis.ets, 2.5)
        self.assertTrue(
            (problem.getUnknowns(mfem_mgis.ets).asNumpy() == 2.5).all())

    def test_values_with_the_shape_of_the_unknowns(self):
        for ordering in ("byNODES", "byVDIM"):
            with self.subTest(ordering=ordering):
                problem = self.build(FiniteElementSpaceOrdering=ordering)
                unknowns = problem.getUnknowns(mfem_mgis.ets).asNumpy()
                values = np.arange(unknowns.size).reshape(unknowns.shape)
                problem.setUnknowns(mfem_mgis.ets, values)
                self.assertTrue((unknowns == values).all())
                # a view with strides
                problem.setUnknowns(mfem_mgis.ets, values[::-1])
                self.assertTrue((unknowns == values[::-1]).all())
                with self.assertRaises(ValueError) as cm:
                    problem.setUnknowns(mfem_mgis.ets, values.T)
                self.assertIn("shape", str(cm.exception))

    def test_numpy_scalars(self):
        problem = self.build()
        for value in (np.float32(3), np.float64(4), np.int64(5)):
            problem.setUnknowns(mfem_mgis.ets, value)
            unknowns = problem.getUnknowns(mfem_mgis.ets).asNumpy()
            self.assertTrue((unknowns == value).all())

    def test_lifetime(self):
        # the problem is not referenced by the caller: the returned field
        # keeps it alive
        def build():
            problem = self.build()
            problem.setUnknowns(mfem_mgis.ets, 3.0)
            return problem.getUnknowns(mfem_mgis.ets)

        field = build()
        gc.collect()
        self.assertTrue((field.asNumpy() == 3.0).all())

    def test_ordering(self):
        # the degrees of freedom are ordered by components when the ordering
        # of the finite element space is `byNODES` and by nodes when it is
        # `byVDIM`: in both cases the index is the first argument of the
        # array and the component the second one
        for ordering in ("byNODES", "byVDIM"):
            with self.subTest(ordering=ordering):
                problem = self.build(FiniteElementSpaceOrdering=ordering)
                n = problem.getUnknowns(mfem_mgis.ets).asNumpy().shape[0]
                flat = np.arange(2 * n, dtype=float)
                problem.setUnknowns(mfem_mgis.ets, flat)
                values = problem.getUnknowns(mfem_mgis.ets).asNumpy()
                self.assertEqual(values.shape, (n, 2))
                if ordering == "byNODES":
                    # the value of the component j at the index i is stored at
                    # the position j * n + i
                    self.assertTrue(
                        np.array_equal(values, flat.reshape(2, n).T))
                else:
                    # the value of the component j at the index i is stored at
                    # the position i * 2 + j
                    self.assertTrue(
                        np.array_equal(values, flat.reshape(n, 2)))

    def test_scalar_field(self):
        # the unknowns of a scalar field are handled through a one-dimensional
        # array
        problem = self.build(UnknownsSize=1)
        values = problem.getUnknowns(mfem_mgis.ets).asNumpy()
        self.assertEqual(values.ndim, 1)
        values[:] = 0.5
        self.assertTrue(
            (problem.getUnknowns(mfem_mgis.ets).asNumpy() == 0.5).all())

    def test_values_cannot_be_resized(self):
        # the array shares its memory with the problem: it cannot be resized
        problem = self.build()
        values = problem.getUnknowns(mfem_mgis.ets).asNumpy()
        with self.assertRaises(ValueError):
            values.resize((values.shape[0] + 1, values.shape[1]))


class DofCoordinatesTest(unittest.TestCase):
    def build(self, **params):
        p = {**mesh_parameters(), "Hypothesis": "PlaneStrain",
             "UnknownsSize": 2}
        p.update(params)
        return mfem_mgis.NonLinearEvolutionProblem(p)

    def test_coordinates_are_exposed(self):
        problem = self.build()
        coords = problem.getUnknownsCoordinates().asNumpy()
        unknowns = problem.getUnknowns(mfem_mgis.ets).asNumpy()
        # the index space is the same as the one of the unknowns
        self.assertEqual(coords.shape[0], unknowns.shape[0])
        # the generated mesh is two-dimensional: two spatial coordinates
        self.assertEqual(coords.shape[1], 2)
        self.assertTrue(np.isfinite(coords).all())

    def test_coordinates_do_not_depend_on_the_ordering(self):
        # the coordinates of the nodes are gathered component-major, whatever
        # the ordering of the degrees of freedom of the finite element space
        arrays = []
        for ordering in ("byNODES", "byVDIM"):
            problem = self.build(FiniteElementSpaceOrdering=ordering)
            arrays.append(problem.getUnknownsCoordinates().asNumpy())
        self.assertTrue(np.array_equal(arrays[0], arrays[1]))

    def test_coordinates_follow_the_finite_element_order(self):
        # the dofs of a higher-order discretization are not the vertices of
        # the mesh: the number of rows follows the finite element order and
        # matches the number of rows of the unknowns
        p1 = self.build()
        p2 = self.build(FiniteElementOrder=2)
        c1 = p1.getUnknownsCoordinates().asNumpy()
        c2 = p2.getUnknownsCoordinates().asNumpy()
        u2 = p2.getUnknowns(mfem_mgis.ets).asNumpy()
        self.assertGreater(c2.shape[0], c1.shape[0])
        self.assertEqual(c2.shape[0], u2.shape[0])
        self.assertTrue(np.isfinite(c2).all())

    def test_coordinates_of_a_mesh_with_nodes(self):
        # the order of the nodes of this mesh is equal to the order of the
        # finite elements, or lower
        mesh = CUBE_MESH
        for order in (1, 2):
            problem = mfem_mgis.NonLinearEvolutionProblem({
                "MeshFileName": mesh, "FiniteElementFamily": "H1",
                "FiniteElementOrder": order, "UnknownsSize": 3,
                "Hypothesis": "Tridimensional"})
            x = problem.getUnknownsCoordinates().asNumpy()
            self.assertEqual(x.shape,
                             problem.getUnknowns(mfem_mgis.ets).asNumpy().shape)
            # every degree of freedom has its own position
            self.assertEqual(len(np.unique(x.round(10), axis=0)), len(x))

    def test_coordinates_are_a_snapshot(self):
        # the returned object owns its coordinates: they remain valid after
        # the problem has been destroyed
        def build():
            return self.build().getUnknownsCoordinates()

        coords = build()
        gc.collect()
        self.assertTrue(np.isfinite(coords.asNumpy()).all())


if __name__ == "__main__":
    unittest.main()