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

import unittest
from pathlib import Path

import mfem_mgis

MESH_FILE = str(Path(__file__).resolve().parents[3] / "tests" / "cube2d.msh")


def build_system():
    return mfem_mgis.PhysicalSystem({"MeshFileName": MESH_FILE})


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
        self.assertEqual(u.as_numpy().shape[1], 2)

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


if __name__ == "__main__":
    unittest.main()