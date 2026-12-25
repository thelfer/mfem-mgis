/*!
 * \file   NonLinearEvolutionProblem.cxx
 * \brief  this file declares the python bindings of the
 * `NonLinearEvolutionProblem` class
 *
 * Only the methods taking parameters are exposed, not the methods taking an
 * object already created, such as the various `addBoundaryCondition` overloads
 * taking a boundary condition. The base class
 * `AbstractNonLinearEvolutionProblem` is not exposed.
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include "MFEMMGIS/PythonBindings.hxx"

#include <map>
#include <memory>
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "MFEMMGIS/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareNonLinearEvolutionProblem(py::module_& m) {
    py::class_<NonLinearEvolutionProblem> cls{m, "NonLinearEvolutionProblem"};
    cls.doc() =
        "class for solving non linear evolution problems.\n"
        "\n"
        "The problem is initialized from a set of parameters, passed as a "
        "dictionary or as keyword arguments. The most common parameters are:\n"
        "\n"
        "- `Parallel` (bool): whether a parallel computation is to be "
        "performed;\n"
        "- `MeshFileName` (str): mesh file;\n"
        "- `FiniteElementFamily` (str): finite element family, `H1` by "
        "default;\n"
        "- `FiniteElementOrder` (int): polynomial approximation order;\n"
        "- `Hypothesis` (str): modelling hypothesis, required.";

    // constructor without context: the parameters are passed as a dictionary
    cls.def(py::init([](const Parameters& p) -> NonLinearEvolutionProblem* {
              mgis::Context ctx;
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            py::arg("params"),
            "initializes the problem from a dictionary of parameters");

    // constructor without context: the parameters are passed as keyword
    // arguments
    cls.def(py::init([](py::kwargs kwargs) -> NonLinearEvolutionProblem* {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            "initializes the problem from keyword arguments");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx,
                        const Parameters& p) -> NonLinearEvolutionProblem* {
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            py::arg("ctx"), py::arg("params"),
            "initializes the problem from a dictionary of parameters and an "
            "explicit context");

    // sets the parameters of the non linear solver
    def(cls, "setSolverParameters",
        &NonLinearEvolutionProblem::setSolverParameters, py::arg("params"),
        "sets the parameters of the non linear solver");

    // adds a uniform Dirichlet boundary condition defined by parameters. This
    // is the parameter-based alternative to the addBoundaryCondition methods,
    // which take a boundary condition object and are not exposed.
    def(cls, "addUniformDirichletBoundaryCondition",
        &NonLinearEvolutionProblem::addUniformDirichletBoundaryCondition,
        py::arg("params"),
        "adds a uniform Dirichlet boundary condition defined by parameters");

    // returns the identifier of the material described by the given parameter,
    // i.e. by its index or by its name. The material descriptor is transparent
    // in python: an integer or a string is accepted.
    def(cls, "getMaterialIdentifier",
        &NonLinearEvolutionProblem::getMaterialIdentifier, py::arg("material"),
        "returns the identifier of the material described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifier of the boundary described by the given parameter,
    // i.e. by its index or by its name
    def(cls, "getBoundaryIdentifier",
        &NonLinearEvolutionProblem::getBoundaryIdentifier, py::arg("boundary"),
        "returns the identifier of the boundary described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifiers of the materials described by the given parameter
    def(cls, "getMaterialsIdentifiers",
        &NonLinearEvolutionProblem::getMaterialsIdentifiers,
        py::arg("material"),
        "returns the identifiers of the materials described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifiers of the boundaries described by the given
    // parameter
    def(cls, "getBoundariesIdentifiers",
        &NonLinearEvolutionProblem::getBoundariesIdentifiers,
        py::arg("boundary"),
        "returns the identifiers of the boundaries described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the number of behaviour integrators assigned to the material
    // described by the given parameter
    def(cls, "getNumberOfBehaviourIntegrators",
        &NonLinearEvolutionProblem::getNumberOfBehaviourIntegrators,
        py::arg("material"),
        "returns the number of behaviour integrators assigned to the material "
        "described by the given parameter, i.e. by its index or by its name");

    // the time step stage enumeration, needed to access the unknowns. The
    // docstring is passed to the constructor: assigning to doc() would fail
    // because pybind11 installs a read-only __doc__ property on enumerations
    py::enum_<TimeStepStage> ts{
        m, "TimeStepStage",
        "enumeration stating whether the state of a material or the value of "
        "the unknowns concerns the beginning or the end of the time step"};
    ts.value("BEGINNING_OF_TIME_STEP",
             TimeStepStage::BEGINNING_OF_TIME_STEP);
    ts.value("END_OF_TIME_STEP", TimeStepStage::END_OF_TIME_STEP);

    // the prediction policy types. As for the enumerations above, the
    // docstring is passed to the constructor
    py::enum_<PredictionStrategy> ps{
        m, "PredictionStrategy",
        "enumeration of the prediction strategies available to make a guess "
        "of the solution at the end of the time step"};
    ps.value("DEFAULT_PREDICTION", PredictionStrategy::DEFAULT_PREDICTION);
    ps.value("BEGINNING_OF_TIME_STEP_PREDICTION",
             PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION);
    ps.value("CONSTANT_GRADIENTS_INTEGRATION_PREDICTION",
             PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION);

    py::enum_<PredictionOperator> po{
        m, "PredictionOperator",
        "enumeration of the prediction operators available to build the "
        "linear system solved by the BEGINNING_OF_TIME_STEP_PREDICTION "
        "strategy"};
    po.value("ELASTIC", PredictionOperator::ELASTIC);
    po.value("SECANT", PredictionOperator::SECANT);
    po.value("TANGENT", PredictionOperator::TANGENT);
    po.value("LAST_ITERATE_OPERATOR",
             PredictionOperator::LAST_ITERATE_OPERATOR);

    py::enum_<IntegrationOperator> io{
        m, "IntegrationOperator",
        "enumeration of the integration operators available to build the "
        "linear system solved by the CONSTANT_GRADIENTS_INTEGRATION_PREDICTION "
        "strategy"};
    io.value("ELASTIC", IntegrationOperator::ELASTIC);
    io.value("SECANT", IntegrationOperator::SECANT);
    io.value("TANGENT", IntegrationOperator::TANGENT);
    io.value("CONSISTENT_TANGENT",
             IntegrationOperator::CONSISTENT_TANGENT);

    py::class_<PredictionPolicy> policy{m, "PredictionPolicy"};
    policy.doc() =
        "structure describing the prediction policy used to make a guess of "
        "the solution at the end of the time step.\n"
        "\n"
        "The DEFAULT_PREDICTION strategy applies the Dirichlet boundary "
        "conditions to the solution at the beginning of the time step; when "
        "the imposed values evolve in time, this may lead to very high "
        "increments of the deformation gradients in the elements close to the "
        "boundaries where the evolving unknowns are imposed. The "
        "BEGINNING_OF_TIME_STEP_PREDICTION strategy avoids this drawback by "
        "solving a linear system";
    policy.def(py::init<>());
    policy.def_readwrite("strategy", &PredictionPolicy::strategy);
    policy.def_readwrite("prediction_operator",
                         &PredictionPolicy::prediction_operator);
    policy.def_readwrite("integration_operator",
                         &PredictionPolicy::integration_operator);
    policy.def_readwrite("null_time_increment",
                         &PredictionPolicy::null_time_increment);

    // sets the prediction policy. This method does not take a context
    cls.def("setPredictionPolicy",
            &NonLinearEvolutionProblem::setPredictionPolicy,
            py::arg("policy"),
            "sets the prediction policy used to make a guess of the solution "
            "at the end of the time step");

    // returns the finite element discretization of the problem. This method
    // does not take a context and returns a concrete object: it is bound as
    // it is
    cls.def("getFiniteElementDiscretization",
            &NonLinearEvolutionProblem::getFiniteElementDiscretization,
            "returns the finite element discretization of the problem, which "
            "is needed to build the boundary conditions");

    // returns the values of the unknowns at the given time step stage. This
    // method does not take a context and returns a reference to an mfem vector:
    // a copy of the values is returned to python as a list
    cls.def("getUnknowns",
            [](NonLinearEvolutionProblem& self, TimeStepStage stage) {
              const auto& u = self.getUnknowns(stage);
              return std::vector<real>(u.begin(), u.end());
            },
            py::arg("time_step_stage"),
            "returns the values of the unknowns at the given time step stage, "
            "as a list");

    // adds a behaviour integrator describing the behaviour of the material
    // described by the given parameter. The library and the behaviour names
    // are the names of the shared library generated by mfront and of the
    // behaviour it contains
    def(cls, "addBehaviourIntegrator",
        static_cast<std::optional<std::map<size_type, size_type>>
        (NonLinearEvolutionProblem::*)(mgis::Context&, const std::string&,
                                       const Parameter&, const std::string&,
                                       const std::string&)>(
            &NonLinearEvolutionProblem::addBehaviourIntegrator),
        py::arg("name"), py::arg("material"), py::arg("library"),
        py::arg("behaviour"),
        "adds a behaviour integrator to the problem. The first argument is the "
        "name of the behaviour generator, e.g. 'Mechanics' or "
        "'MicromorphicDamage', the second one describes the material the "
        "behaviour is assigned to, i.e. by its index or by its name, the third "
        "one is the name of the shared library generated by mfront and the "
        "last one is the name of the behaviour");
    def(cls, "addBehaviourIntegrator",
        static_cast<std::optional<std::map<size_type, size_type>>
        (NonLinearEvolutionProblem::*)(mgis::Context&, const std::string&,
                                       const Parameter&, const std::string&,
                                       const std::string&,
                                       const Parameters&)>(
            &NonLinearEvolutionProblem::addBehaviourIntegrator),
        py::arg("name"), py::arg("material"), py::arg("library"),
        py::arg("behaviour"), py::arg("params"),
        "same as the overload above, with additional parameters");

    // returns the material associated with the given behaviour integrator
    // index. Only the non const overload is exposed: setting material
    // properties and external state variables requires a mutable access
    def(cls, "getMaterial",
        static_cast<OptionalReference<Material> (NonLinearEvolutionProblem::*)(
            mgis::Context&, const Parameter&, const size_type)>(
            &NonLinearEvolutionProblem::getMaterial),
        py::arg("material"), py::arg("behaviour_integrator"),
        "returns the material associated with the material described by the "
        "given parameter and the given behaviour integrator index, i.e. 0 for "
        "the state at the beginning of the time step and 1 for the state at "
        "the end of the time step");

    // adds a boundary condition. The object taking overloads are exposed for
    // the boundary conditions, because the loading evolutions cannot be
    // passed through the parameters
    def(cls, "addBoundaryCondition",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&,
            std::unique_ptr<AbstractDirichletBoundaryCondition>)>(
            &NonLinearEvolutionProblem::addBoundaryCondition),
        py::arg("boundary_condition"),
        "adds the given Dirichlet boundary condition to the problem. The "
        "ownership of the boundary condition is transferred to the problem");
    def(cls, "addBoundaryCondition",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::unique_ptr<AbstractBoundaryCondition>)>(
            &NonLinearEvolutionProblem::addBoundaryCondition),
        py::arg("boundary_condition"),
        "adds the given boundary condition to the problem. The ownership of "
        "the boundary condition is transferred to the problem");

    // sets the linear solver used by the non linear solver. The overload
    // taking a LinearSolverHandler is not exposed
    def(cls, "setLinearSolver",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::setLinearSolver),
        py::arg("name"), py::arg("params"),
        "sets the linear solver named `name`, with the given parameters. The "
        "supported names depend on the configuration of the library, e.g. "
        "'CGSolver', 'GMRESSolver' or 'UMFPackSolver'");

    // adds a post-processing described by parameters. The overload taking a
    // std::function is not exposed
    def(cls, "addPostProcessing",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::addPostProcessing),
        py::arg("name"), py::arg("params"),
        "adds the post-processing described by the given name and parameters");

    // solves the problem over the given time step. The result is not returned:
    // an exception is raised if the resolution failed
    def(cls, "solve", &NonLinearEvolutionProblem::solve, py::arg("t"),
        py::arg("dt"),
        "solves the problem over the time step starting at time `t` with the "
        "increment `dt`. An exception is raised if the resolution failed");

    // commits the time step, i.e. the state at the end of the time step becomes
    // the state at the beginning of the next time step
    def(cls, "update", &NonLinearEvolutionProblem::update,
        "commits the current time step, i.e. the state at the end of the time "
        "step becomes the state at the beginning of the next time step");

    // executes the post-processings
    def(cls, "executePostProcessings",
        &NonLinearEvolutionProblem::executePostProcessings, py::arg("t"),
        py::arg("dt"),
        "executes the post-processings at the end of the time step starting at "
        "time `t` with the increment `dt`");
    def(cls, "executeInitialPostProcessings",
        &NonLinearEvolutionProblem::executeInitialPostProcessings, py::arg("t"),
        "executes the initial post-processings at time `t`");

  }  // end of declareNonLinearEvolutionProblem

}  // end of namespace mfem_mgis::python