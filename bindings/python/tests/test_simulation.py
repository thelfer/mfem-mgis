"""Tests of the python bindings of the `Simulation` class.

A simulation requires a `NonLinearEvolutionProblem`, which is built from a
mesh file of the C++ test suite. Running the simulation requires a complete
physical setup (materials and behaviours), which is out of scope for these
unit tests: they check that the constructors and the methods are exposed,
that the error handling works as expected and that the `run` method reports
errors cleanly, e.g. the failure of an initialization task or the absence of
a behaviour integrator.
"""

import sys
import unittest

import numpy as np

import mfem_mgis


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


class SimulationTest(unittest.TestCase):
    def test_class_is_exposed(self):
        self.assertTrue(hasattr(mfem_mgis, "Simulation"))

    def test_get_parameters_description(self):
        descriptions = mfem_mgis.Simulation.getParametersDescription()
        self.assertIsInstance(descriptions, dict)
        self.assertIn("Times", descriptions)
        self.assertIn("MaximalTimeIncrement", descriptions)
        self.assertIn("ConvergenceFailureHandler", descriptions)

    def test_constructor_dict_form_reports_missing_times(self):
        # the Times parameter is required, so an empty dictionary is invalid
        problem = build_problem()
        with self.assertRaises(RuntimeError) as cm:
            mfem_mgis.Simulation(problem, {})
        self.assertIn("Times", str(cm.exception))

    def test_constructor_kwargs_form(self):
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, Times=[0.0, 0.5, 1.0])
        self.assertEqual(simulation.getTimes(), [0.0, 0.5, 1.0])

    def test_constructor_list_form(self):
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
        self.assertEqual(simulation.getTimes(), [0.0, 1.0])

    def test_constructor_with_context(self):
        problem = build_problem()
        ctx = mfem_mgis.Context()
        simulation = mfem_mgis.Simulation(ctx, problem, {"Times": [0.0, 1.0]})
        self.assertEqual(simulation.getTimes(), [0.0, 1.0])
        simulation = mfem_mgis.Simulation(ctx, problem, [0.0, 1.0])
        self.assertEqual(simulation.getTimes(), [0.0, 1.0])

    def test_constructor_with_context_and_kwargs(self):
        problem = build_problem()
        ctx = mfem_mgis.Context()
        simulation = mfem_mgis.Simulation(ctx, problem, Times=[0.0, 1.0])
        self.assertEqual(simulation.getTimes(), [0.0, 1.0])

    def test_constructor_with_named_arguments(self):
        problem = build_problem()
        ctx = mfem_mgis.Context()
        for kwargs in (
            {"problem": problem, "times": [0.0, 1.0]},
            {"problem": problem, "params": {"Times": [0.0, 1.0]}},
            {"ctx": ctx, "problem": problem, "times": [0.0, 1.0]},
            {"ctx": ctx, "problem": problem, "params": {"Times": [0.0, 1.0]}},
        ):
            simulation = mfem_mgis.Simulation(**kwargs)
            self.assertEqual(simulation.getTimes(), [0.0, 1.0])

    def test_simulation_keeps_the_problem_alive(self):
        # the simulation only stores a pointer to the problem: the problem must
        # not be destroyed before the simulation
        ctx = mfem_mgis.Context()
        for build in (
            lambda p: mfem_mgis.Simulation(p, [0.0, 1.0]),
            lambda p: mfem_mgis.Simulation(p, {"Times": [0.0, 1.0]}),
            lambda p: mfem_mgis.Simulation(p, Times=[0.0, 1.0]),
            lambda p: mfem_mgis.Simulation(ctx, p, [0.0, 1.0]),
            lambda p: mfem_mgis.Simulation(ctx, p, {"Times": [0.0, 1.0]}),
            lambda p: mfem_mgis.Simulation(ctx, p, Times=[0.0, 1.0]),
        ):
            problem = build_problem()
            reference_count = sys.getrefcount(problem)
            simulation = build(problem)
            self.assertEqual(sys.getrefcount(problem), reference_count + 1)
            del simulation
            self.assertEqual(sys.getrefcount(problem), reference_count)

    def test_invalid_times_are_rejected(self):
        problem = build_problem()
        # the times must be at least two and ordered
        with self.assertRaises(RuntimeError):
            mfem_mgis.Simulation(problem, [1.0, 0.0])
        with self.assertRaises(RuntimeError):
            mfem_mgis.Simulation(problem, [0.0])
        with self.assertRaises(RuntimeError):
            mfem_mgis.Simulation(problem, [0.0, 0.0, 1.0])

    def test_time_step_management_methods(self):
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
        # invalid values raise
        with self.assertRaises(RuntimeError):
            simulation.setMaximumNumberOfTimeSteps(0)
        with self.assertRaises(RuntimeError):
            simulation.setNumberOfTimeStepsBetweenPostProcessings(0)
        with self.assertRaises(RuntimeError):
            simulation.setTimeBetweenPostProcessings(0.0)
        # valid values do not raise
        simulation.setMaximumNumberOfTimeSteps(10)
        simulation.setNumberOfTimeStepsBetweenPostProcessings(2)
        simulation.setTimeBetweenPostProcessings(0.5)
        simulation.unsetMaximumNumberOfTimeSteps()
        simulation.unsetNumberOfTimeStepsBetweenPostProcessings()
        simulation.unsetTimeBetweenPostProcessings()
        # the versions with context are exposed as well
        ctx = mfem_mgis.Context()
        simulation.setMaximumNumberOfTimeSteps(ctx, 5)
        with self.assertRaises(RuntimeError):
            simulation.setMaximumNumberOfTimeSteps(ctx, 0)

    def test_tasks_and_validators_are_exposed(self):
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
        simulation.addInitializationTask(lambda: None)
        simulation.addInitializationTask("initialization", lambda: None)
        simulation.addPostProcessingTask(lambda: None)
        simulation.addPostProcessingTask("post-processing", lambda: None)
        simulation.addTimeStepValidator(lambda: (True, 0.1))
        simulation.addTimeStepValidator("validator", lambda: (True, 0.1))

    def test_run_reports_failing_initialization_task(self):
        # the initialization tasks are performed before the physical
        # computation: a failing task stops the simulation with an
        # unrecoverable error
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])

        def failing_task():
            raise RuntimeError("task failure")

        simulation.addInitializationTask(failing_task)
        with self.assertRaises(mfem_mgis.UnrecoverableError) as cm:
            simulation.run()
        self.assertIn("task failure", str(cm.exception))

    def test_task_adding_tasks(self):
        # the tasks added by a task are not executed by the loop which
        # executes this task
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
        calls, arrays = [], []

        def task():
            calls.append("task")
            for _ in range(100):
                simulation.addInitializationTask(
                    lambda: calls.append("added task"))
            # use again the memory released by the library, if any
            arrays.extend(np.full(32, 0.5) for _ in range(100))

        for _ in range(3):
            simulation.addInitializationTask(task)
        with self.assertRaises(mfem_mgis.UnrecoverableError) as cm:
            simulation.run()
        self.assertIn("no behaviour integrator", str(cm.exception))
        self.assertEqual(calls, 3 * ["task"])

    def test_run_reports_missing_behaviour_integrators(self):
        # the problem has no behaviour integrator: the simulation must report
        # a clean error instead of aborting the process
        problem = build_problem()
        simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
        with self.assertRaises(mfem_mgis.UnrecoverableError) as cm:
            simulation.run()
        self.assertIn("no behaviour integrator", str(cm.exception))

    def test_object_taking_methods_are_not_exposed(self):
        # addMonitor and addTimeIncrementComputer take objects that are not
        # exposed and must not be exposed
        cls = mfem_mgis.Simulation
        self.assertFalse(hasattr(cls, "addMonitor"))
        self.assertFalse(hasattr(cls, "addTimeIncrementComputer"))

    def test_physical_system_is_supported(self):
        # the simulation drives the coupling scheme set in the physical
        # system: the constructors taking a physical system are exposed. A
        # physical system without a coupling scheme fails at run time with a
        # clean error
        ps = mfem_mgis.PhysicalSystem(mesh_parameters())
        simulation = mfem_mgis.Simulation(ps, [0.0, 1.0])
        with self.assertRaises(mfem_mgis.UnrecoverableError) as cm:
            simulation.run()
        self.assertIn("no coupling scheme", str(cm.exception))


if __name__ == "__main__":
    unittest.main()