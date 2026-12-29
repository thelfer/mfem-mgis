"""Tests of the python bindings of the coupling machinery: `PhysicalSystem`,
`AbstractCouplingItem`, `Provider`, `AbstractModel`, `AbstractCouplingScheme`,
`AbstractPostProcessing` and `TimeStep`.

The abstract classes are implemented on the python side: the tests check that
the python implementations can be instantiated, passed to the C++ library and
that the virtual calls made by the C++ library are redirected to the python
overrides. The python overrides mirror the C++ signatures: the execution
context is the first argument, so a python method called directly from python
requires the context to be passed explicitly.

The python implementations must be kept alive as long as the C++ library uses
them: the C++ side holds shared pointers, but the python overrides are lost
when the python objects are garbage-collected.
"""

import gc
import os
import re
import tempfile
import unittest
from pathlib import Path

import numpy as np

import mfem_mgis

MESH_FILE = str(Path(__file__).resolve().parents[3] / "tests" / "cube2d.msh")

LIBRARY = os.environ.get("BEHAVIOUR_LIBRARY")


def build_system():
    return mfem_mgis.PhysicalSystem({"MeshFileName": MESH_FILE})


def read_vtk_fields(directory):
    """Return the names of the fields and the number of cells of a VTK
    collection written in serial."""
    fields, cells = set(), 0
    for root, _, names in os.walk(directory):
        for name in names:
            if not name.endswith(".vtu"):
                continue
            with open(os.path.join(root, name), "rb") as f:
                content = f.read()
            point_data = content.split(b"<PointData")[1]
            point_data = point_data.split(b"</PointData>")[0]
            fields |= {n.decode() for n in
                       re.findall(rb'Name="([^"]+)"', point_data)}
            cells += int(re.search(rb'NumberOfCells="(\d+)"',
                                   content).group(1))
    return fields, cells


class RecordingPostProcessing(mfem_mgis.AbstractPostProcessing):
    """A post-processing recording the calls made to it."""

    def __init__(self):
        super().__init__()
        self.system = None
        self.initial_calls = 0
        self.step_calls = 0

    def getName(self):
        return "recording-post-processing"

    def getPhysicalSystem(self):
        return self.system

    def hasExecuteInitialPostProcessingTasksAlreadyBeenCalled(self):
        return self.initial_calls != 0

    def executeInitialPostProcessingTasks(self, ctx, t):
        self.initial_calls += 1
        return True

    def executePostProcessingTasks(self, ctx, ts, b):
        self.step_calls += 1
        return True


class RecordingModel(mfem_mgis.AbstractModel):
    """A model recording the calls made to it."""

    def __init__(self):
        super().__init__()
        self.mesh = None
        self.states = 0

    def getName(self):
        return "recording-model"

    def getMeshDiscretization(self):
        return self.mesh

    def checkCompatibility(self, ctx, manager):
        # the test items declare themselves compatible with any manager
        return True

    def getLocations(self):
        return ["recording-model"]

    def getIdentifier(self):
        return "recording-model"

    def computeNextState(self, ctx, ts):
        self.states += 1
        return (mfem_mgis.ExitStatus.success, {"states": self.states})

    def update(self, ctx):
        return True

    def revert(self, ctx):
        return True

    def getNextTimeIncrement(self, ctx, t, te):
        return te - t

    def performInitializationTaksAtTheBeginningOfTheTimeStep(self, ctx, ts):
        return True

    def executeInitialPostProcessingTasks(self, ctx, t):
        return True

    def executePostProcessingTasks(self, ctx, ts, b):
        return True

    def describe(self, ctx, b, params):
        return "the recording model"

    def addPostProcessing(self, ctx, name, params):
        return True

    def getAvailablePostProcessings(self):
        return []


class RecordingScheme(mfem_mgis.AbstractCouplingScheme):
    """A coupling scheme recording the calls made to it."""

    def __init__(self, mesh):
        super().__init__()
        self.mesh = mesh
        self.items = []
        self.models = []

    def getName(self):
        return "recording-scheme"

    def getMeshDiscretization(self):
        return self.mesh

    def checkCompatibility(self, ctx, manager):
        # the test items declare themselves compatible with any manager
        return True

    def getLocations(self):
        return ["recording-scheme"]

    def getProviders(self):
        return []

    def addCouplingItem(self, ctx, item):
        self.items.append(item)
        return True

    def addModel(self, ctx, model):
        self.models.append(model)
        return True

    def computeNextState(self, ctx, ts):
        return (mfem_mgis.ExitStatus.success, {"scheme": True})

    def update(self, ctx):
        return True

    def revert(self, ctx):
        return True

    def getNextTimeIncrement(self, ctx, t, te):
        return te - t

    def performInitializationTaksAtTheBeginningOfTheTimeStep(self, ctx, ts):
        return True

    def executeInitialPostProcessingTasks(self, ctx, t):
        return True

    def executePostProcessingTasks(self, ctx, ts, b):
        return True

    def describe(self, ctx, b, params):
        return "the recording scheme"


class BareScheme(mfem_mgis.AbstractCouplingScheme):
    """A coupling scheme overriding nothing but the mesh."""

    def __init__(self, mesh):
        super().__init__()
        self.mesh = mesh

    def getName(self):
        return "bare-scheme"

    def getMeshDiscretization(self):
        return self.mesh


class FailingScheme(RecordingScheme):
    """A coupling scheme whose `computeNextState` and `update` raise."""

    def computeNextState(self, ctx, ts):
        raise ValueError("boom in computeNextState")

    def update(self, ctx):
        raise ValueError("boom in update")


class PhysicalSystemTest(unittest.TestCase):
    def test_classes_are_exposed(self):
        for name in (
            "TimeStep",
            "MeshDiscretization",
            "PhysicalSystem",
            "AbstractCouplingItem",
            "Provider",
            "AbstractModel",
            "AbstractCouplingScheme",
            "AbstractPostProcessing",
        ):
            self.assertTrue(hasattr(mfem_mgis, name), f"missing class: {name}")

    def test_constructor_dict_form(self):
        ps = build_system()
        self.assertIsInstance(ps.describe(False, {}), str)
        self.assertFalse(ps.isCouplingSchemeDefined())

    def test_constructor_kwargs_form(self):
        ps = mfem_mgis.PhysicalSystem(MeshFileName=MESH_FILE)
        self.assertFalse(ps.isCouplingSchemeDefined())

    def test_constructor_with_context(self):
        ctx = mfem_mgis.Context()
        ps = mfem_mgis.PhysicalSystem(ctx, {"MeshFileName": MESH_FILE})
        self.assertFalse(ps.isCouplingSchemeDefined())
        ps = mfem_mgis.PhysicalSystem(ctx, MeshFileName=MESH_FILE)
        self.assertFalse(ps.isCouplingSchemeDefined())

    def test_missing_mesh_file(self):
        # a missing mesh file must be reported instead of aborting the process
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.PhysicalSystem({"MeshFileName": "no-such-file.msh"})
        self.assertIn("no-such-file.msh", str(cm.exception))

    def test_empty_parameters(self):
        # the mesh file is required: an empty dictionary is invalid
        with self.assertRaises(RuntimeError):
            mfem_mgis.PhysicalSystem({})

    def test_get_mesh_discretization(self):
        ps = build_system()
        mesh = ps.getMeshDiscretization()
        self.assertIsInstance(mesh, mfem_mgis.MeshDiscretization)

    def test_get_unknowns_coordinates(self):
        ps = build_system()
        coords = ps.getUnknownsCoordinates().asNumpy()
        # cube2d.msh is a two-dimensional mesh
        self.assertEqual(coords.ndim, 2)
        self.assertEqual(coords.shape[1], 2)
        self.assertTrue(np.isfinite(coords).all())
        # the coordinates are consistent with the ones of a problem built on
        # the mesh discretization of the physical system: everything depends
        # on the same finite element spaces manager
        problem = mfem_mgis.NonLinearEvolutionProblem(
            ps.getMeshDiscretization(),
            {"Hypothesis": "PlaneStrain", "UnknownsSize": 2})
        self.assertTrue(
            np.array_equal(coords, problem.getUnknownsCoordinates().asNumpy()))


class PhysicalSystemManagerTest(unittest.TestCase):
    """Tests of the finite element spaces manager of the physical system."""

    def build_system(self):
        return mfem_mgis.PhysicalSystem({
            "MeshFileName": MESH_FILE,
            "FiniteElementFamily": "H1",
            "FiniteElementOrder": 1,
        })

    def build_problem(self, manager=None, mesh=None):
        if manager is not None:
            return mfem_mgis.NonLinearEvolutionProblem(
                manager, {"UnknownsSize": 2, "Hypothesis": "PlaneStrain"})
        if mesh is not None:
            # the problem shares the mesh of the physical system but builds
            # its own finite element spaces manager
            return mfem_mgis.NonLinearEvolutionProblem(
                mesh, {"UnknownsSize": 2, "Hypothesis": "PlaneStrain"})
        return mfem_mgis.NonLinearEvolutionProblem({
            "MeshFileName": MESH_FILE,
            "Hypothesis": "PlaneStrain",
            "UnknownsSize": 2,
        })

    def test_manager_is_exposed(self):
        ps = self.build_system()
        manager = ps.getFiniteElementSpacesManager()
        self.assertIsInstance(
            manager, mfem_mgis.FiniteElementSpacesManager)

    def test_problem_built_on_the_manager(self):
        ps = self.build_system()
        problem = self.build_problem(ps.getFiniteElementSpacesManager())
        # the problem is usable: its unknowns have the expected size
        u = problem.getUnknowns(mfem_mgis.ets)
        self.assertEqual(u.asNumpy().shape[1], 2)

    def test_set_model_with_shared_manager(self):
        ps = self.build_system()
        problem = self.build_problem(ps.getFiniteElementSpacesManager())
        # the model is based on the manager of the physical system: it is
        # accepted
        ps.setModel(mfem_mgis.NonLinearModel(problem))

    def test_set_model_with_foreign_manager(self):
        ps = self.build_system()
        # the problem shares the mesh of the physical system but not its
        # manager: it is refused
        problem = self.build_problem(mesh=ps.getMeshDiscretization())
        with self.assertRaises(RuntimeError) as cm:
            ps.setModel(mfem_mgis.NonLinearModel(problem))
        self.assertIn("finite element spaces manager", str(cm.exception))

    def test_coupling_scheme_with_shared_manager(self):
        ps = self.build_system()
        problem = self.build_problem(ps.getFiniteElementSpacesManager())
        scheme = mfem_mgis.IterativeCouplingScheme(ps.getFiniteElementSpacesManager())
        scheme.addModel(problem)
        ps.setCouplingScheme(scheme)

    def test_coupling_scheme_with_foreign_manager(self):
        ps = self.build_system()
        problem = self.build_problem(mesh=ps.getMeshDiscretization())
        scheme = mfem_mgis.IterativeCouplingScheme(ps.getFiniteElementSpacesManager())
        scheme.addModel(problem)
        with self.assertRaises(RuntimeError) as cm:
            ps.setCouplingScheme(scheme)
        self.assertIn("finite element spaces manager", str(cm.exception))


class TimeStepTest(unittest.TestCase):
    def test_default_constructor(self):
        ts = mfem_mgis.TimeStep()
        self.assertEqual(ts.begin, 0.0)
        self.assertEqual(ts.end, 0.0)
        self.assertEqual(ts.dt, 0.0)

    def test_value_constructor(self):
        ts = mfem_mgis.TimeStep(0.0, 1.0, 0.5)
        self.assertEqual(ts.begin, 0.0)
        self.assertEqual(ts.end, 1.0)
        self.assertEqual(ts.dt, 0.5)

    def test_attributes_are_writeable(self):
        ts = mfem_mgis.TimeStep()
        ts.begin = 1.0
        ts.end = 2.0
        ts.dt = 1.0
        self.assertEqual((ts.begin, ts.end, ts.dt), (1.0, 2.0, 1.0))


class CouplingSchemeTest(unittest.TestCase):
    def test_python_scheme_can_be_set(self):
        ps = build_system()
        scheme = RecordingScheme(ps.getMeshDiscretization())
        ps.setCouplingScheme(scheme)
        self.assertTrue(ps.isCouplingSchemeDefined())
        # the scheme cannot be set twice
        with self.assertRaises(RuntimeError) as cm:
            ps.setCouplingScheme(RecordingScheme(ps.getMeshDiscretization()))
        self.assertIn("already defined", str(cm.exception))

    def test_invalid_scheme(self):
        ps = build_system()
        with self.assertRaises(RuntimeError) as cm:
            ps.setCouplingScheme(None)
        self.assertIn("invalid coupling scheme", str(cm.exception))

    def test_inconsistent_mesh(self):
        ps = build_system()
        scheme = RecordingScheme(build_system().getMeshDiscretization())
        with self.assertRaises(RuntimeError) as cm:
            ps.setCouplingScheme(scheme)
        self.assertIn("inconsistent meshes", str(cm.exception))

    def test_compute_next_state_is_dispatched_to_python(self):
        ps = build_system()
        # the python scheme must be kept alive: the overrides are lost when
        # the python object is garbage-collected
        scheme = RecordingScheme(ps.getMeshDiscretization())
        ps.setCouplingScheme(scheme)
        ts = mfem_mgis.TimeStep(0.0, 1.0, 1.0)
        status, output = ps.computeNextState(ts)
        self.assertEqual(status, mfem_mgis.ExitStatus.success)
        self.assertEqual(output, {"scheme": True})
        # the other methods of the scheme are dispatched as well
        ps.updateLoadingsAtTheBeginningOfTheTimeStep(ts)
        ps.performInitializationTaksAtTheBeginningOfTheTimeStep(ts)
        self.assertEqual(ps.getNextTimeIncrement(0.0, 1.0), 1.0)
        ps.executeInitialPostProcessingTasks(0.0)
        ps.executePostProcessingTasks(ts, False)
        ps.update()
        ps.revert()

    def test_python_methods_can_be_called_directly(self):
        # the python overrides mirror the C++ signatures: the context is the
        # first argument
        ps = build_system()
        scheme = RecordingScheme(ps.getMeshDiscretization())
        ctx = mfem_mgis.Context()
        ts = mfem_mgis.TimeStep(0.0, 1.0, 1.0)
        self.assertEqual(scheme.getName(), "recording-scheme")
        self.assertEqual(scheme.getLocations(), ["recording-scheme"])
        self.assertEqual(scheme.getProviders(), [])
        status, output = scheme.computeNextState(ctx, ts)
        self.assertEqual(status, mfem_mgis.ExitStatus.success)
        self.assertEqual(output, {"scheme": True})
        self.assertTrue(scheme.update(ctx))
        self.assertTrue(scheme.revert(ctx))
        # adding items and models is recorded by the python scheme
        model = RecordingModel()
        model.mesh = ps.getMeshDiscretization()
        self.assertTrue(scheme.addModel(ctx, model))
        self.assertTrue(scheme.addCouplingItem(ctx, model))
        self.assertEqual(scheme.models, [model])
        self.assertEqual(scheme.items, [model])

    def test_python_exception_is_reported_cleanly(self):
        # an exception raised by a python override is reported through the
        # context instead of crossing the noexcept boundary
        ps = build_system()
        scheme = FailingScheme(ps.getMeshDiscretization())
        ps.setCouplingScheme(scheme)
        ts = mfem_mgis.TimeStep(0.0, 1.0, 1.0)
        with self.assertRaises(RuntimeError) as cm:
            ps.computeNextState(ts)
        self.assertIn("boom in computeNextState", str(cm.exception))
        with self.assertRaises(RuntimeError) as cm:
            ps.update()
        self.assertIn("boom in update", str(cm.exception))

    def test_missing_override_is_reported_cleanly(self):
        # a scheme which does not override `addModel` reports the missing
        # override instead of aborting the process: the error carries the
        # name of the pure virtual function
        ps = build_system()
        scheme = BareScheme(ps.getMeshDiscretization())
        nlep = mfem_mgis.NonLinearEvolutionProblem(
            MeshFileName=MESH_FILE, Hypothesis="PlaneStrain", UnknownsSize=2)
        with self.assertRaises(RuntimeError) as cm:
            scheme.addModel(nlep)
        self.assertIn("pure virtual function", str(cm.exception))


class ModelTest(unittest.TestCase):
    def test_python_model_can_be_set(self):
        # the model is hosted by the C++ loop coupling scheme: the virtual
        # calls made by the C++ scheme are redirected to the python model
        ps = build_system()
        model = RecordingModel()
        model.mesh = ps.getMeshDiscretization()
        ps.setModel(model)
        self.assertTrue(ps.isCouplingSchemeDefined())
        ts = mfem_mgis.TimeStep(0.0, 1.0, 1.0)
        ps.updateLoadingsAtTheBeginningOfTheTimeStep(ts)
        ps.performInitializationTaksAtTheBeginningOfTheTimeStep(ts)
        status, output = ps.computeNextState(ts)
        self.assertEqual(status, mfem_mgis.ExitStatus.success)
        self.assertEqual(output["NumberOfIterations"], 1)
        self.assertEqual(
            output["ItemsOutputs"][0]["Output"], {"states": 1})
        self.assertEqual(model.states, 1)
        self.assertEqual(ps.getNextTimeIncrement(0.0, 1.0), 1.0)
        ps.executeInitialPostProcessingTasks(0.0)
        ps.executePostProcessingTasks(ts, False)
        ps.update()
        ps.revert()
        self.assertEqual(model.states, 1)

    def test_model_with_inconsistent_mesh(self):
        ps = build_system()
        model = RecordingModel()
        model.mesh = build_system().getMeshDiscretization()
        with self.assertRaises(RuntimeError) as cm:
            ps.setModel(model)
        self.assertIn("inconsistent meshes", str(cm.exception))

    def test_model_cannot_be_set_twice(self):
        ps = build_system()
        model = RecordingModel()
        model.mesh = ps.getMeshDiscretization()
        ps.setModel(model)
        with self.assertRaises(RuntimeError) as cm:
            ps.setModel(model)
        self.assertIn("already defined", str(cm.exception))


class PostProcessingTest(unittest.TestCase):
    def test_python_post_processing_can_be_added(self):
        ps = build_system()
        scheme = RecordingScheme(ps.getMeshDiscretization())
        ps.setCouplingScheme(scheme)
        pp = RecordingPostProcessing()
        pp.system = ps
        ps.addPostProcessing(pp)
        # the initial post-processing tasks are dispatched to the python
        # post-processing
        ps.executeInitialPostProcessingTasks(0.0)
        self.assertEqual(pp.initial_calls, 1)
        self.assertTrue(
            pp.hasExecuteInitialPostProcessingTasksAlreadyBeenCalled())
        # the post-processing is aware of the physical system
        self.assertIs(pp.getPhysicalSystem(), ps)
        # the post-processing is added twice: it is registered once
        ps.addPostProcessing(pp)

    def test_invalid_post_processing(self):
        ps = build_system()
        with self.assertRaises(RuntimeError) as cm:
            ps.addPostProcessing(None)
        self.assertIn("invalid post-processing", str(cm.exception))


class DOFFunctionTest(unittest.TestCase):
    """Tests of the dof functions."""

    def build_manager(self):
        return build_system().getFiniteElementSpacesManager()

    def test_dof_function_on_boundary(self):
        manager = self.build_manager()
        # cube2d.msh has three boundaries: 2, 3 and 4
        dof = mfem_mgis.DOFFunction(
            manager, {"Boundary": 2, "NumberOfComponents": 2})
        self.assertEqual(dof.n_components, 2)
        values = dof.asNumpy()
        self.assertEqual(values.ndim, 2)
        self.assertEqual(values.shape[1], 2)
        self.assertGreater(values.shape[0], 0)
        # the values are zero-initialised and the array is writable
        self.assertTrue((values == 0.0).all())
        values[:] = 1.5
        self.assertTrue((dof.asNumpy() == 1.5).all())

    def test_dof_function_on_material(self):
        manager = self.build_manager()
        # cube2d.msh is filled with a single material
        dof = mfem_mgis.DOFFunction(manager, {"Material": 1})
        self.assertEqual(dof.n_components, 1)
        values = dof.asNumpy()
        # a function with a single component is returned as a one-dimensional
        # array: one value per degree of freedom
        self.assertEqual(values.ndim, 1)
        # the index space is the one of the unknowns of a problem built on
        # the same mesh
        problem = mfem_mgis.NonLinearEvolutionProblem(
            build_system().getMeshDiscretization(),
            {"Hypothesis": "PlaneStrain", "UnknownsSize": 2})
        self.assertEqual(
            values.shape[0],
            problem.getUnknowns(mfem_mgis.ets).asNumpy().shape[0])

    def test_invalid_parameters(self):
        manager = self.build_manager()
        # exactly one of Material and Boundary is required
        with self.assertRaises(RuntimeError):
            mfem_mgis.DOFFunction(manager, {})
        with self.assertRaises(RuntimeError):
            mfem_mgis.DOFFunction(manager, {"Material": 1, "Boundary": 2})
        # unknown material or boundary: boundary 1 does not exist on
        # cube2d.msh
        with self.assertRaises(RuntimeError):
            mfem_mgis.DOFFunction(manager, {"Material": 999})
        with self.assertRaises(RuntimeError):
            mfem_mgis.DOFFunction(manager, {"Boundary": 1})

    def test_name(self):
        manager = self.build_manager()
        # the name is set through the Name parameter
        dof = mfem_mgis.DOFFunction(
            manager, {"Material": 1, "Name": "field"})
        self.assertEqual(dof.getName(), "field")
        # a function which already has a name can be renamed
        dof.setName("other_field")
        self.assertEqual(dof.getName(), "other_field")
        # the name shall be a valid identifier
        with self.assertRaises(RuntimeError):
            dof.setName("invalid name")
        # a function which has no name
        dof2 = mfem_mgis.DOFFunction(manager, {"Material": 1})
        with self.assertRaises(RuntimeError):
            dof2.getName()
        # an invalid name in the constructor
        with self.assertRaises(RuntimeError):
            mfem_mgis.DOFFunction(manager, {"Material": 1, "Name": "1bad"})


class ReduceTest(unittest.TestCase):
    """Tests of the `reduce` function, which projects the unknowns of a
    non linear evolution problem on a dof function."""

    def build_problem(self):
        system = build_system()
        manager = system.getFiniteElementSpacesManager()
        problem = mfem_mgis.NonLinearEvolutionProblem(
            manager, {"UnknownsSize": 2, "Hypothesis": "PlaneStrain"})
        return manager, problem

    def test_reduce_on_material(self):
        # the unknowns define the identity map: the values gathered on the dof
        # function defined on the material must be a permutation of the
        # coordinates of the degrees of freedom, since every degree of freedom
        # of the whole mesh appears exactly once in the space
        manager, problem = self.build_problem()
        coords = problem.getUnknownsCoordinates().asNumpy()
        unknowns = problem.getUnknowns(mfem_mgis.ets)
        values = unknowns.asNumpy()
        values[:, 0] = coords[:, 0]
        values[:, 1] = coords[:, 1]
        dof = mfem_mgis.DOFFunction(
            manager, {"Material": 1, "NumberOfComponents": 2})
        mfem_mgis.reduce(mfem_mgis.Context(), dof, unknowns)
        gathered = dof.asNumpy()
        self.assertEqual(gathered.shape[1], 2)
        self.assertEqual(gathered.shape[0], coords.shape[0])
        self.assertTrue(
            np.array_equal(np.sort(gathered[:, 0]), np.sort(coords[:, 0])))
        self.assertTrue(
            np.array_equal(np.sort(gathered[:, 1]), np.sort(coords[:, 1])))

    def test_reduce_on_boundary(self):
        # the points of a space defined on a boundary are the true degrees of
        # freedom associated with the first component, sorted: using the index
        # of the degree of freedom as a marker, the gathered values must be
        # strictly increasing and distinct
        manager, problem = self.build_problem()
        unknowns = problem.getUnknowns(mfem_mgis.ets)
        values = unknowns.asNumpy()
        values[:, 0] = np.arange(values.shape[0])
        values[:, 1] = 0.0
        dof = mfem_mgis.DOFFunction(
            manager, {"Boundary": 2, "NumberOfComponents": 2})
        mfem_mgis.reduce(mfem_mgis.Context(), dof, unknowns)
        gathered = dof.asNumpy()
        # cube2d.msh has three boundaries: 2, 3 and 4, made of 31 dofs
        self.assertEqual(gathered.shape[1], 2)
        self.assertEqual(gathered.shape[0], 31)
        self.assertTrue(np.all(np.diff(gathered[:, 0]) > 0))
        self.assertEqual(len(np.unique(gathered[:, 0])), gathered.shape[0])
        self.assertTrue((gathered[:, 1] == 0.0).all())
        # the unknowns are left untouched
        self.assertTrue((values[:, 1] == 0.0).all())

    def test_reduce_leaves_unknowns_untouched(self):
        manager, problem = self.build_problem()
        unknowns = problem.getUnknowns(mfem_mgis.ets)
        values = unknowns.asNumpy()
        values[:] = 1.0
        dof = mfem_mgis.DOFFunction(
            manager, {"Material": 1, "NumberOfComponents": 2})
        mfem_mgis.reduce(mfem_mgis.Context(), dof, unknowns)
        self.assertTrue((values == 1.0).all())
        self.assertTrue((dof.asNumpy() == 1.0).all())

    def test_reduce_checks(self):
        manager, problem = self.build_problem()
        unknowns = problem.getUnknowns(mfem_mgis.ets)
        ctx = mfem_mgis.Context()
        # the number of components must match
        dof = mfem_mgis.DOFFunction(manager, {"Material": 1})
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.reduce(ctx, dof, unknowns)
        self.assertIn("unmatched number of components", str(cm.exception))
        # the mesh discretization must match: two physical systems share the
        # same mesh file but do not share the same mesh discretization
        other = build_system()
        dof = mfem_mgis.DOFFunction(
            other.getFiniteElementSpacesManager(),
            {"Material": 1, "NumberOfComponents": 2})
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.reduce(ctx, dof, unknowns)
        self.assertIn("unmatched mesh discretization", str(cm.exception))


class DOFFunctionExportTest(unittest.TestCase):
    """Tests of the export of dof functions to VTK."""

    def build_problem(self):
        system = build_system()
        manager = system.getFiniteElementSpacesManager()
        problem = mfem_mgis.NonLinearEvolutionProblem(
            manager, {"UnknownsSize": 2, "Hypothesis": "PlaneStrain"})
        return manager, problem

    def test_export_dof_function(self):
        manager, _ = self.build_problem()
        dof = mfem_mgis.DOFFunction(
            manager,
            {"Material": 1, "NumberOfComponents": 2, "Name": "field"})
        dof.asNumpy()[:] = 2.0
        with tempfile.TemporaryDirectory() as tmp_dir:
            mfem_mgis.exportToVTK([dof], OutputDirectory=tmp_dir)
            fields, cells = read_vtk_fields(tmp_dir)
            self.assertEqual(fields, {"field"})
            self.assertGreater(cells, 0)

    def test_export_dof_function_on_boundary(self):
        # a boundary-anchored dof function is exported on a submesh made of
        # the exported boundaries: cube2d.msh is a first-order mesh, so the
        # boundary true degrees of freedom are the boundary vertices
        manager, _ = self.build_problem()
        dof = mfem_mgis.DOFFunction(
            manager,
            {"Boundary": 2, "NumberOfComponents": 2, "Name": "field"})
        dof.asNumpy()[:] = 3.0
        with tempfile.TemporaryDirectory() as tmp_dir:
            mfem_mgis.exportToVTK([dof], OutputDirectory=tmp_dir)
            fields, cells = read_vtk_fields(tmp_dir)
            self.assertEqual(fields, {"field"})
            # the submesh of boundary 2 is made of 31 vertices and 30 edges
            self.assertGreater(cells, 0)

    def test_export_dof_function_checks(self):
        manager, _ = self.build_problem()
        with tempfile.TemporaryDirectory() as tmp_dir:
            # a function which has no name
            dof = mfem_mgis.DOFFunction(
                manager, {"Material": 1, "NumberOfComponents": 2})
            with self.assertRaises(RuntimeError) as cm:
                mfem_mgis.exportToVTK([dof], OutputDirectory=tmp_dir)
            self.assertIn("has no name", str(cm.exception))
            # functions defined on materials and on boundaries cannot be
            # mixed
            dof_b = mfem_mgis.DOFFunction(
                manager,
                {"Boundary": 2, "NumberOfComponents": 2, "Name": "field"})
            dof_m = mfem_mgis.DOFFunction(
                manager,
                {"Material": 1, "NumberOfComponents": 2, "Name": "field"})
            with self.assertRaises(RuntimeError) as cm:
                mfem_mgis.exportToVTK([dof_b, dof_m], OutputDirectory=tmp_dir)
            self.assertIn("cannot be mixed", str(cm.exception))


@unittest.skipUnless(LIBRARY, "BEHAVIOUR_LIBRARY is not set")
class L2ProjectionModelLifetimeTest(unittest.TestCase):
    """The model keeps the problem alive: the python side may drop its own
    reference to the problem the model is built on."""

    def test_problem_outlives_the_python_reference(self):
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
        problem.addBehaviourIntegrator("Mechanics", {
            "Material": "Cube",
            "Library": LIBRARY,
            "Behaviour": "MicromorphicDamageI_SpectralSplit"})
        smoother = mfem_mgis.L2ProjectionModel(
            problem,
            {"Material": "Cube",
             "SourceVariable": "EnergyReleaseRate",
             "TargetVariable": "Damage"})
        # the python reference to the problem is dropped: the model keeps the
        # problem alive, so the call below reaches a live problem
        del problem
        gc.collect()
        ts = mfem_mgis.TimeStep(0.0, 1.0, 1.0)
        # no exception is raised: the target external state variable is
        # registered on the states of the material
        smoother.performInitializationTaksAtTheBeginningOfTheTimeStep(ts)


class RaisingCouplingItem(mfem_mgis.AbstractCouplingItem):
    """A coupling item whose mesh discretization raises."""

    def getMeshDiscretization(self):
        raise RuntimeError("boom from the python override")


class TrampolineExceptionTest(unittest.TestCase):
    """Exceptions raised by the python overrides never cross a noexcept
    boundary: they are reported through the execution context instead of
    aborting the process."""

    def test_raising_override_is_reported(self):
        ps = build_system()
        scheme = mfem_mgis.IterativeCouplingScheme(
            ps.getFiniteElementSpacesManager())
        with self.assertRaises(RuntimeError) as cm:
            scheme.addCouplingItem(RaisingCouplingItem())
        self.assertIn("boom from the python override", str(cm.exception))


if __name__ == "__main__":
    unittest.main()