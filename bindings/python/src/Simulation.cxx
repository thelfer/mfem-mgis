/*!
 * \file   Simulation.cxx
 * \brief  this file declares the python bindings of the `Simulation` class
 *
 * The constructors taking a `NonLinearEvolutionProblem` and a `PhysicalSystem`
 * are exposed. The methods taking objects that are not exposed yet, such as
 * the monitors and the time increment computers, are not declared either.
 *
 * The `SimulationOutput` structure, which derives from `Parameters`, is not
 * exposed as a python class: it is converted to a python dictionary, as the
 * parameters are.
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <vector>

#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/PythonBindings.hxx"
#include "MFEMMGIS/Simulation.hxx"

namespace py = pybind11;

namespace pybind11::detail {

  /*!
   * \brief type caster used to expose the `SimulationOutput` structure
   *
   * A `SimulationOutput` is a `Parameters`: it is not exposed as a python
   * class and it is converted to a python dictionary, as the parameters are.
   * It can only be returned to python: it can not be built from python.
   */
  template <>
  struct type_caster<mfem_mgis::SimulationOutput> {
    PYBIND11_TYPE_CASTER(mfem_mgis::SimulationOutput, const_name("dict"));

    bool load(handle, bool) {
      // a SimulationOutput is never loaded from python
      return false;
    }

    static handle cast(const mfem_mgis::SimulationOutput& src,
                       return_value_policy,
                       handle) {
      return mfem_mgis::python::detail::parameters_to_python(src).release();
    }
  };  // end of type_caster<SimulationOutput>

}  // end of namespace pybind11::detail

namespace mfem_mgis::python {

  // the simulation only stores a pointer to the problem: the constructors use
  // the `keep_alive` policy so that the problem outlives the simulation
  void declareSimulation(py::module_& m) {
    py::class_<Simulation> cls{m, "Simulation"};
    cls.doc() =
        "class handling the computation of the evolution of the state of a "
        "physical system over a given number of temporal sequences.\n"
        "\n"
        "The simulation is initialized from a non linear evolution problem and "
        "a set of parameters, passed as a dictionary or as keyword arguments. "
        "The main parameters are:\n"
        "\n"
        "- `Times` (list of floats): times defining the temporal sequences, "
        "required;\n"
        "- `TimeIncrementComputer` (dict): strategy used to determine the next "
        "time step;\n"
        "- `ConvergenceFailureHandler` (dict): strategy used to handle the "
        "convergence failures of the resolution;\n"
        "- `TimeStepValidator` (dict): strategy used to validate the time "
        "step.\n"
        "\n"
        "The `getParametersDescription` static method returns the description "
        "of all the supported parameters.";

    // constructor without context: the parameters are passed as a dictionary
    cls.def(py::init([](NonLinearEvolutionProblem& problem,
                        const Parameters& parameters) {
              mgis::Context ctx;
              return std::make_unique<Simulation>(ctx, problem, parameters);
            }),
            py::arg("problem"), py::arg("params"), py::keep_alive<1, 2>(),
            "initializes the simulation from a non linear evolution problem "
            "and a dictionary of parameters");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx, NonLinearEvolutionProblem& problem,
                        const Parameters& parameters) {
              return std::make_unique<Simulation>(ctx, problem, parameters);
            }),
            py::arg("ctx"), py::arg("problem"), py::arg("params"),
            py::keep_alive<1, 3>(),
            "initializes the simulation from a non linear evolution problem, "
            "a dictionary of parameters and an explicit context");

    // constructor without context: the times are passed as a list
    cls.def(py::init([](NonLinearEvolutionProblem& problem,
                        std::vector<real> times) {
              mgis::Context ctx;
              Simulation::TimesDescription times_description{
                  std::span<const real>{times.data(), times.size()}};
              return std::make_unique<Simulation>(ctx, problem, times_description);
            }),
            py::arg("problem"), py::arg("times"), py::keep_alive<1, 2>(),
            "initializes the simulation from a non linear evolution problem "
            "and a list of times defining the temporal sequences");

    // constructor with context: the context is passed explicitly and the
    // times are passed as a list
    cls.def(py::init([](mgis::Context& ctx, NonLinearEvolutionProblem& problem,
                        std::vector<real> times) {
              Simulation::TimesDescription times_description{
                  std::span<const real>{times.data(), times.size()}};
              return std::make_unique<Simulation>(ctx, problem, times_description);
            }),
            py::arg("ctx"), py::arg("problem"), py::arg("times"),
            py::keep_alive<1, 3>(),
            "initializes the simulation from a non linear evolution problem, "
            "a list of times defining the temporal sequences and an explicit "
            "context");

    // constructors taking a physical system: the simulation drives the
    // coupling scheme set in the physical system

    // constructor without context: the parameters are passed as a dictionary
    cls.def(py::init([](PhysicalSystem& ps, const Parameters& parameters) {
              mgis::Context ctx;
              return std::make_unique<Simulation>(ctx, ps, parameters);
            }),
            py::arg("physical_system"), py::arg("params"),
            py::keep_alive<1, 2>(),
            "initializes the simulation from a physical system and a "
            "dictionary of parameters");

    // constructor with context: the parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx, PhysicalSystem& ps,
                        const Parameters& parameters) {
              return std::make_unique<Simulation>(ctx, ps, parameters);
            }),
            py::arg("ctx"), py::arg("physical_system"), py::arg("params"),
            py::keep_alive<1, 3>(),
            "initializes the simulation from a physical system, a dictionary "
            "of parameters and an explicit context");

    // constructor without context: the times are passed as a list
    cls.def(py::init([](PhysicalSystem& ps, std::vector<real> times) {
              mgis::Context ctx;
              Simulation::TimesDescription times_description{
                  std::span<const real>{times.data(), times.size()}};
              return std::make_unique<Simulation>(ctx, ps, times_description);
            }),
            py::arg("physical_system"), py::arg("times"),
            py::keep_alive<1, 2>(),
            "initializes the simulation from a physical system and a list of "
            "times defining the temporal sequences");

    // constructor with context: the times are passed as a list
    cls.def(py::init([](mgis::Context& ctx, PhysicalSystem& ps,
                        std::vector<real> times) {
              Simulation::TimesDescription times_description{
                  std::span<const real>{times.data(), times.size()}};
              return std::make_unique<Simulation>(ctx, ps, times_description);
            }),
            py::arg("ctx"), py::arg("physical_system"), py::arg("times"),
            py::keep_alive<1, 3>(),
            "initializes the simulation from a physical system, a list of "
            "times defining the temporal sequences and an explicit context");

    // the constructors taking keyword arguments accept any name: they are
    // registered last, so that the names of the arguments of the other
    // constructors are recognised

    // constructor without context: the parameters are passed as keyword
    // arguments
    cls.def(py::init([](NonLinearEvolutionProblem& problem,
                        py::kwargs kwargs) {
              auto parameters = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_unique<Simulation>(ctx, problem, parameters);
            }),
            py::arg("problem"), py::keep_alive<1, 2>(),
            "initializes the simulation from a non linear evolution problem "
            "and keyword arguments");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as keyword arguments
    cls.def(py::init([](mgis::Context& ctx, NonLinearEvolutionProblem& problem,
                        py::kwargs kwargs) {
              auto parameters = detail::convertKwargsToParameters(kwargs);
              return std::make_unique<Simulation>(ctx, problem, parameters);
            }),
            py::arg("ctx"), py::arg("problem"), py::keep_alive<1, 3>(),
            "initializes the simulation from a non linear evolution problem, "
            "keyword arguments and an explicit context");

    // sets the maximum number of time steps performed by a call to the run
    // method
    def(cls, "setMaximumNumberOfTimeSteps",
        &Simulation::setMaximumNumberOfTimeSteps, py::arg("n"),
        "sets the maximum number of time steps performed by a call to the run "
        "method.\n"
        "\n"
        "Once this maximum number of time steps is reached, the simulation is "
        "stopped without error.");

    // clears the maximum number of time steps
    cls.def("unsetMaximumNumberOfTimeSteps",
            &Simulation::unsetMaximumNumberOfTimeSteps,
            "clears the maximum number of time steps");

    // sets the post-processing periodicity
    def(cls, "setNumberOfTimeStepsBetweenPostProcessings",
        &Simulation::setNumberOfTimeStepsBetweenPostProcessings, py::arg("n"),
        "sets the number of time steps between two post-processings marked as "
        "'explicitly requested by the user'");

    // clears the post-processing periodicity
    cls.def("unsetNumberOfTimeStepsBetweenPostProcessings",
            &Simulation::unsetNumberOfTimeStepsBetweenPostProcessings,
            "clears the post-processing periodicity");

    // sets the time between post-processings
    def(cls, "setTimeBetweenPostProcessings",
        &Simulation::setTimeBetweenPostProcessings, py::arg("dt"),
        "sets the time between two post-processings marked as 'explicitly "
        "requested by the user'");

    // clears the time between post-processings
    cls.def("unsetTimeBetweenPostProcessings",
            &Simulation::unsetTimeBetweenPostProcessings,
            "clears the time between post-processings");

    // adds a task to be performed at the beginning of the simulation
    cls.def("addInitializationTask",
            static_cast<void (Simulation::*)(
                const Simulation::InitializationTask&)>(
                &Simulation::addInitializationTask),
            py::arg("task"),
            "adds a task to be performed at the beginning of the simulation");

    cls.def("addInitializationTask",
            static_cast<void (Simulation::*)(
                const std::string&, const Simulation::InitializationTask&)>(
                &Simulation::addInitializationTask),
            py::arg("name"), py::arg("task"),
            "adds a named task to be performed at the beginning of the "
            "simulation");

    // adds a task to be performed at the end of a time step
    cls.def("addPostProcessingTask",
            static_cast<void (Simulation::*)(
                const Simulation::PostProcessingTask&)>(
                &Simulation::addPostProcessingTask),
            py::arg("task"),
            "adds a task to be performed at the end of a time step");

    cls.def("addPostProcessingTask",
            static_cast<void (Simulation::*)(
                const std::string&, const Simulation::PostProcessingTask&)>(
                &Simulation::addPostProcessingTask),
            py::arg("name"), py::arg("task"),
            "adds a named task to be performed at the end of a time step");

    // adds a user defined time step validator
    cls.def("addTimeStepValidator",
            static_cast<void (Simulation::*)(
                const Simulation::ExternalTimeStepValidator&)>(
                &Simulation::addTimeStepValidator),
            py::arg("validator"),
            "adds a user defined time step validator.\n"
            "\n"
            "The validator is a callable taking no argument and returning a "
            "pair made of a boolean stating if the time step is valid and of "
            "a recommended time increment.");

    cls.def(
        "addTimeStepValidator",
        static_cast<void (Simulation::*)(
            const std::string&, const Simulation::ExternalTimeStepValidator&)>(
            &Simulation::addTimeStepValidator),
        py::arg("name"), py::arg("validator"),
        "adds a named user defined time step validator");

    // returns the current time description as a list of times. The returned
    // list is updated by the run method: it holds the times that are still
    // to be covered.
    cls.def(
        "getTimes",
        [](const Simulation& self) {
          const auto& times = self.getTimes();
          return std::vector<real>{times.cbegin(), times.cend()};
        },
        "returns the list of times defining the temporal sequences");

    // returns a description of the parameters of a simulation
    cls.def_static("getParametersDescription",
                   &Simulation::getParametersDescription,
                   "returns a description of the parameters of a simulation");

    // runs the simulation. The result type is monadic: recoverable and
    // unrecoverable errors raise exceptions. Otherwise the pair made of the
    // exit status and the output of the simulation is returned, the output
    // being converted to a python dictionary.
    def(cls, "run", &Simulation::run,
        "runs the simulation.\n"
        "\n"
        "The pair made of the exit status and of the output of the simulation "
        "is returned. A `recoverableError` raises a `RecoverableError` and an "
        "`unrecoverableError` raises an `UnrecoverableError`. The output is "
        "converted to a python dictionary.");

  }  // end of declareSimulation

}  // end of namespace mfem_mgis::python