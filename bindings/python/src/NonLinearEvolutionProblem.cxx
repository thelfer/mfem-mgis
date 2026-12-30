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
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/BehaviourIntegratorIdentifier.hxx"
#include "MFEMMGIS/DofCoordinates.hxx"
#include "MFEMMGIS/FiniteElementSpacesManager.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/PythonBindings.hxx"
#include "MFEMMGIS/UnknownsFunction.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareNonLinearEvolutionProblem(py::module_& m) {
    // the shared pointer holder is required so that python instances can be
    // passed to the C++ functions taking shared pointers, e.g.
    // `AbstractCouplingScheme::addModel`
    py::class_<NonLinearEvolutionProblem,
               std::shared_ptr<NonLinearEvolutionProblem>>
        cls{m, "NonLinearEvolutionProblem"};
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
    cls.def(py::init([](const Parameters& p) {
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, p);
            }),
            py::arg("params"),
            "initializes the problem from a dictionary of parameters");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx,
                        const Parameters& p) {
              return std::make_shared<NonLinearEvolutionProblem>(ctx, p);
            }),
            py::arg("ctx"), py::arg("params"),
            "initializes the problem from a dictionary of parameters and an "
            "explicit context");

    // the constructors taking keyword arguments accept any name: they are
    // registered last, so that the names of the arguments of the other
    // constructors are recognised

    // constructor without context: the parameters are passed as keyword
    // arguments
    cls.def(py::init([](py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, p);
            }),
            "initializes the problem from keyword arguments");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as keyword arguments
    cls.def(py::init([](mgis::Context& ctx,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              return std::make_shared<NonLinearEvolutionProblem>(ctx, p);
            }),
            py::arg("ctx"),
            "initializes the problem from keyword arguments and an explicit "
            "context");

    // constructors sharing an existing mesh discretization: they are required
    // to build a problem whose mesh is the mesh of a physical system or of a
    // coupling scheme, since mesh discretizations are compared by identity
    // when coupling items are added to a coupling scheme

    // constructor without context: the mesh discretization is passed
    // explicitly and the parameters are passed as a dictionary
    cls.def(py::init([](MeshDiscretization& md,
                        const Parameters& p) {
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, md, p);
            }),
            py::arg("mesh"), py::arg("params"),
            "initializes the problem from an existing mesh discretization and "
            "a dictionary of parameters");

    // constructor with context: the mesh discretization and the context are
    // passed explicitly and the parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx, MeshDiscretization& md,
                        const Parameters& p) {
              return std::make_shared<NonLinearEvolutionProblem>(ctx, md, p);
            }),
            py::arg("ctx"), py::arg("mesh"), py::arg("params"),
            "initializes the problem from an existing mesh discretization, a "
            "dictionary of parameters and an explicit context");

    // constructor without context: the mesh discretization is passed
    // explicitly and the parameters are passed as keyword arguments
    cls.def(py::init([](MeshDiscretization& md,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, md, p);
            }),
            py::arg("mesh"),
            "initializes the problem from an existing mesh discretization and "
            "keyword arguments");

    // constructor with context: the mesh discretization and the context are
    // passed explicitly and the parameters are passed as keyword arguments
    cls.def(py::init([](mgis::Context& ctx, MeshDiscretization& md,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              return std::make_shared<NonLinearEvolutionProblem>(ctx, md, p);
            }),
            py::arg("ctx"), py::arg("mesh"),
            "initializes the problem from an existing mesh discretization, "
            "keyword arguments and an explicit context");

    // constructors taking a finite element spaces manager: the finite element
    // discretization of the problem is built on top of the given manager, so
    // that the problem can be coupled with the problems built on the same
    // manager, e.g. the manager of a physical system
    cls.def(py::init([](const FiniteElementSpacesManager& manager,
                        const Parameters& p) {
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, manager, p);
            }),
            py::arg("manager"), py::arg("params"),
            "initializes the problem from a finite element spaces manager and "
            "a dictionary of parameters");
    cls.def(py::init([](mgis::Context& ctx,
                        const FiniteElementSpacesManager& manager,
                        const Parameters& p) {
              return std::make_shared<NonLinearEvolutionProblem>(ctx, manager, p);
            }),
            py::arg("ctx"), py::arg("manager"), py::arg("params"),
            "initializes the problem from a finite element spaces manager, a "
            "dictionary of parameters and an explicit context");
    cls.def(py::init([](const FiniteElementSpacesManager& manager,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_shared<NonLinearEvolutionProblem>(ctx, manager,
                                                                 p);
            }),
            py::arg("manager"),
            "initializes the problem from a finite element spaces manager and "
            "keyword arguments");
    cls.def(py::init([](mgis::Context& ctx,
                        const FiniteElementSpacesManager& manager,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              return std::make_shared<NonLinearEvolutionProblem>(ctx, manager,
                                                                 p);
            }),
            py::arg("ctx"), py::arg("manager"),
            "initializes the problem from a finite element spaces manager, "
            "keyword arguments and an explicit context");

    // sets the parameters of the non linear solver
    def(cls, "setSolverParameters",
        &NonLinearEvolutionProblem::setSolverParameters, py::arg("params"),
        "sets the parameters of the non linear solver");

    // adds a boundary condition or a multi-point constraint from its name and
    // parameters: the name is looked up in the `BoundaryConditionFactory` and
    // in the `ConstraintFactory`. The addBoundaryCondition overloads taking a
    // boundary condition object are not exposed
    def(cls, "addBoundaryCondition",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::addBoundaryCondition),
        py::arg("name"), py::arg("params"),
        "adds a boundary condition or a multi-point constraint from its name "
        "and parameters.\n"
        "\n"
        "The name is looked up in the `BoundaryConditionFactory` and in the "
        "`ConstraintFactory`. The declared boundary conditions are "
        "`UniformDirichlet`, `UniformImposedPressure` and "
        "`UniformHeatSource`.");

    // registers a loading evolution, i.e. a time-dependent load, from its name
    // and parameters: the parameters are a dictionary with a unique entry
    // mapping the type of the loading evolution, as declared in the
    // `LoadingEvolutionFactory`, to its parameters. The addLoadingEvolution
    // overload taking a loading evolution object is not exposed
    def(cls, "addLoadingEvolution",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameter&)>(
            &NonLinearEvolutionProblem::addLoadingEvolution),
        py::arg("name"), py::arg("params"),
        "registers a loading evolution, a time-dependent load, from its name "
        "and parameters.\n"
        "\n"
        "The parameters are either a raw number, which is converted to a "
        "constant loading evolution, or a dictionary with a unique entry "
        "mapping the type "
        "of the loading evolution, as declared in the "
        "`LoadingEvolutionFactory` "
        "(`Data` or `Formula`), to its parameters, for instance "
        "{'Data': {'Values': {'0.0': 0.0, '1.0': 1.0}}} or "
        "{'Formula': {'Formula': '2*t'}}. The `Data` type also accepts the "
        "'Times' and 'Values' lists, which are easier to build from numpy "
        "arrays: {'Data': {'Times': [0.0, 1.0], 'Values': [0.0, 1.0]}}. For "
        "the `Formula` type, a plain string is accepted as a shorthand: "
        "{'Formula': '2*t'} is equivalent to "
        "{'Formula': {'Formula': '2*t'}}. A constant "
        "evolution can also be written {'Constant': 0.0}. The "
        "registered loading evolution can be referenced by name through the "
        "`LoadingEvolution` parameter of the boundary conditions.");

    // same method, with a python callable: a FunctionLoadingEvolution is
    // built internally from the callable. This implementation is not declared
    // in the `LoadingEvolutionFactory`, because it cannot be built from
    // parameters
    def(cls, "addLoadingEvolution",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view,
            const std::function<real(const real)>&)>(
            &NonLinearEvolutionProblem::addLoadingEvolution),
        py::arg("name"), py::arg("loading"),
        "registers a loading evolution, a time-dependent load, defined by a "
        "python callable.\n"
        "\n"
        "The callable takes the time and returns the value of the loading, "
        "e.g. `lambda t: 2*t`. A `FunctionLoadingEvolution` holding a copy "
        "of the callable is built internally and registered under the given "
        "name: this implementation is not declared in the "
        "`LoadingEvolutionFactory`, because it cannot be built from "
        "parameters. An exception is raised if the argument is not "
        "callable. If the callable raises, the error is reported when the "
        "loading evolution is evaluated.");

    // adds a post-processing from its name and parameters: the name is looked
    // up in the `PostProcessingFactory`. The addPostProcessing overload taking
    // a post-processing callback is not exposed: the Simulation class provides
    // addPostProcessingTask for this purpose
    def(cls, "addPostProcessing",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::addPostProcessing),
        py::arg("name"), py::arg("params"),
        "adds a post-processing from its name and parameters.\n"
        "\n"
        "The name is looked up in the post-processing factory: the available "
        "post-processings export the results to VTK or compute quantities "
        "integrated over the domain, e.g. the resultant forces on a boundary, "
        "the mean thermodynamic forces or the stored and dissipated energies. "
        "The post-processings registered on the problem are executed by the "
        "simulation at each time step and write their results to the files "
        "given by their parameters, e.g. `OutputFileName`. An exception is "
        "raised if the name is not registered or if the parameters are not "
        "suitable.");

    // executes the initial post-processings: they are executed before the
    // first time step. The post-processings registered with addPostProcessing
    // are executed automatically by the simulation; these methods are useful
    // when the time loop is driven manually
    def(cls, "executeInitialPostProcessings",
        &NonLinearEvolutionProblem::executeInitialPostProcessings, py::arg("t"),
        "executes the initial post-processings.\n"
        "\n"
        "The initial post-processings are executed before the first time "
        "step, at time `t`. Nothing is returned: an exception is raised if "
        "the execution failed.");

    def(cls, "executePostProcessings",
        &NonLinearEvolutionProblem::executePostProcessings, py::arg("t"),
        py::arg("dt"),
        "executes the registered post-processings.\n"
        "\n"
        "The post-processings registered with addPostProcessing are executed "
        "at the end of the time step spanning from `t` to `t + dt`. Nothing "
        "is returned: an exception is raised if the execution failed. The "
        "simulation executes the post-processings automatically: this method "
        "is useful when the time loop is driven manually.");

    // sets the prediction policy from parameters: the `Strategy` and
    // `Operator` parameters are strings naming the prediction strategy and
    // the prediction operator. The overload taking a `PredictionPolicy`
    // object is not exposed
    def(cls, "setPredictionPolicy",
        static_cast<bool (NonLinearEvolutionProblem::*)(mgis::Context&,
                                                        const Parameters&)>(
            &NonLinearEvolutionProblem::setPredictionPolicy),
        py::arg("params"),
        "sets the prediction policy.\n"
        "\n"
        "The policy is described by two string parameters: `Strategy`, the "
        "prediction strategy, and `Operator`, the prediction operator. The "
        "valid strategies are `DEFAULT_PREDICTION`, "
        "`BEGINNING_OF_TIME_STEP_PREDICTION` and "
        "`CONSTANT_GRADIENTS_INTEGRATION_PREDICTION`; the valid operators "
        "are `ELASTIC`, `SECANT`, `TANGENT` and `LAST_ITERATE_OPERATOR`. "
        "The default strategy uses the solution at the beginning of the "
        "time step, modified by applying the Dirichlet boundary conditions, "
        "as the initial guess of the solution at the end of the time step. "
        "An exception is raised if a parameter is missing or if its value "
        "does not name a valid strategy or operator.");

    // the identifier of a behaviour integrator, as returned by the
    // addBehaviourIntegrator method
    py::class_<BehaviourIntegratorIdentifier> obi{
        m, "BehaviourIntegratorIdentifier"};
    obi.doc() =
        "identifier of a behaviour integrator, made of the identifier "
        "of the material the behaviour integrator belongs to and the "
        "identifier of the behaviour integrator";
    obi.def(py::init<size_type, size_type>(), py::arg("material"),
            py::arg("id"))
        .def_readwrite("material", &BehaviourIntegratorIdentifier::material)
        .def_readwrite("identifier", &BehaviourIntegratorIdentifier::identifier)
        .def(py::self == py::self)
        .def(py::self != py::self);

    // adds a behaviour integrator. The material is described by the given
    // parameter, i.e. by its index or by its name, and the behaviour is loaded
    // from the given library. The method returns the list of identifiers of
    // the associated behaviour integrators, one per material.
    def(cls, "addBehaviourIntegrator",
        static_cast<std::optional<std::vector<BehaviourIntegratorIdentifier>> (
            NonLinearEvolutionProblem::*)(mgis::Context&, const std::string&,
                                          const Parameter&, const std::string&,
                                          const std::string&)>(
            &NonLinearEvolutionProblem::addBehaviourIntegrator),
        py::arg("name"), py::arg("material"), py::arg("library"),
        py::arg("behaviour"),
        "adds a behaviour integrator for the materials described by the given "
        "parameter, i.e. by its index or by its name.\n"
        "\n"
        "The behaviour is loaded from the library named `library` and the "
        "behaviour named `behaviour`. The method returns the list of "
        "identifiers of the associated behaviour integrators, one per "
        "material.");

    // same as the overload above, with additional parameters passed to the
    // behaviour integrator
    def(cls, "addBehaviourIntegrator",
        static_cast<std::optional<std::vector<BehaviourIntegratorIdentifier>> (
            NonLinearEvolutionProblem::*)(
            mgis::Context&, const std::string&, const Parameter&,
            const std::string&, const std::string&, const Parameters&)>(
            &NonLinearEvolutionProblem::addBehaviourIntegrator),
        py::arg("name"), py::arg("material"), py::arg("library"),
        py::arg("behaviour"), py::arg("params"),
        "adds a behaviour integrator for the materials described by the given "
        "parameter, i.e. by its index or by its name.\n"
        "\n"
        "The behaviour is loaded from the library named `library` and the "
        "behaviour named `behaviour`. The additional parameters are passed to "
        "the behaviour integrator. The method returns the list of identifiers "
        "of the associated behaviour integrators, one per material.");

    // same method, with a dictionary of parameters: the `Material`, `Library`
    // and `Behaviour` parameters are required. The dictionary can be passed
    // as a python dictionary or as keyword arguments.
    def(cls, "addBehaviourIntegrator",
        static_cast<std::optional<std::vector<BehaviourIntegratorIdentifier>> (
            NonLinearEvolutionProblem::*)(mgis::Context&, const std::string&,
                                          const Parameters&)>(
            &NonLinearEvolutionProblem::addBehaviourIntegrator),
        py::arg("name"), py::arg("params"),
        "adds a behaviour integrator described by a dictionary of "
        "parameters.\n"
        "\n"
        "Three parameters are required: `Material` describes the materials "
        "the behaviour integrator is assigned to, i.e. by their index or by "
        "their name; `Library` is the name of the library holding the "
        "behaviour and `Behaviour` is the name of the behaviour. Any other "
        "parameter is passed to the behaviour integrator. The method returns "
        "the list of identifiers of the associated behaviour integrators, "
        "one per material.\n"
        "\n"
        "The parameters can be passed as a dictionary or as keyword "
        "arguments.");

    // sets the linear solver, given by its name and parameters. The overload
    // taking a linear solver object is not exposed.
    def(cls, "setLinearSolver",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::setLinearSolver),
        py::arg("name"), py::arg("params"),
        "sets the linear solver, given by its name and parameters.\n"
        "\n"
        "An exception is raised if no linear solver is declared with the "
        "given name.");

    // sets the linear solver used for the elimination of the degrees of
    // freedom associated with the multi-point constraints
    def(cls, "setEliminationLinearSolver",
        static_cast<bool (NonLinearEvolutionProblem::*)(
            mgis::Context&, std::string_view, const Parameters&)>(
            &NonLinearEvolutionProblem::setEliminationLinearSolver),
        py::arg("name"), py::arg("params"),
        "sets the linear solver used for the elimination of the degrees of "
        "freedom associated with the multi-point constraints, given by its "
        "name and parameters.\n"
        "\n"
        "An exception is raised if no linear solver is declared with the "
        "given name.");

    // solves the non linear problem over the given time step. Nothing is
    // returned: an exception is raised if the resolution failed.
    def(cls, "solve", &NonLinearEvolutionProblem::solve, py::arg("t"),
        py::arg("dt"),
        "solves the non linear problem over the given time step.\n"
        "\n"
        "The time step spans from `t` to `t + dt`. Nothing is returned: an "
        "exception is raised if the resolution failed.");

    // reverts the state of the problem to the state at the beginning of the
    // time step: the unknowns and the state of the materials are restored.
    // This is used to discard a time step, e.g. after a convergence failure
    def(cls, "revert", &NonLinearEvolutionProblem::revert,
        "reverts the state of the problem to the state at the beginning of "
        "the time step.\n"
        "\n"
        "The unknowns at the end of the time step are replaced by the "
        "unknowns at the beginning of the time step and the state of the "
        "materials is rolled back. This is used to discard a time step, "
        "e.g. after a convergence failure.");

    // updates the state of the problem to the state at the end of the time
    // step: the unknowns and the state of the materials are committed. This
    // is used to validate a time step
    def(cls, "update", &NonLinearEvolutionProblem::update,
        "updates the state of the problem to the state at the end of the "
        "time step.\n"
        "\n"
        "The unknowns at the beginning of the time step are replaced by the "
        "unknowns at the end of the time step and the state of the materials "
        "is updated. This is used to commit a time step.");
    // returns the unknowns at the given time step stage. The returned
    // `UnknownsFunction` wraps the `mfem::Vector` holding the unknowns: it shares
    // its memory with the problem, so modifying the numpy array returned by
    // its `asNumpy` method modifies the unknowns.
    cls.def("getUnknowns",
            [](NonLinearEvolutionProblem& self, TimeStepStage stage) {
              auto& u = self.getUnknowns(stage);
              const auto fed = self.getFiniteElementDiscretization();
              return UnknownsFunction{&u,
                                      mfem_mgis::getNumberOfComponents(fed),
                                      getFiniteElementSpaceOrdering(fed),
                                      fed};
            },
            py::arg("time_step_stage"),
            // the returned field keeps the problem alive
            py::keep_alive<0, 1>(),
            "returns the unknowns at the given time step stage.\n"
            "\n"
            "The returned `UnknownsFunction` wraps the vector holding the "
            "unknowns: it shares its memory with the problem. The numpy array "
            "returned by its `asNumpy` method is a view of the unknowns: "
            "modifying it modifies the problem. See `setUnknowns` to set the "
            "unknowns.");

    // sets the values of the unknowns at the given time step stage. This is
    // the way to set the initial state of the problem, e.g. the initial
    // temperature field of a heat transfer problem. The values are either a
    // single real number, which is assigned to all the unknowns, or a
    // sequence whose length matches the number of unknowns, which is copied
    // into the unknowns.
    cls
        .def(
            "setUnknowns",
            [](NonLinearEvolutionProblem& self, TimeStepStage stage,
               const py::object& values) {
              auto& u = self.getUnknowns(stage);
              if ((!py::isinstance<py::sequence>(values)) &&
                  (!py::isinstance<py::array>(values)) &&
                  py::hasattr(values, "__float__")) {
                // a python number or a numpy scalar
                u = py::float_(values).cast<real>();
                return;
              }
              if (py::isinstance<py::array>(values) &&
                  (py::cast<py::array>(values).ndim() == 2)) {
                // same layout as the array returned by `getUnknowns`
                const auto fed = self.getFiniteElementDiscretization();
                const auto nc = mfem_mgis::getNumberOfComponents(fed);
                const auto n = static_cast<size_type>(u.Size()) / nc;
                const auto by_nodes = getFiniteElementSpaceOrdering(fed) ==
                                      mfem::Ordering::byNODES;
                const auto array =
                    values.cast<py::array_t<real, py::array::forcecast>>();
                if ((array.shape(0) != n) || (array.shape(1) != nc)) {
                  throw std::invalid_argument(
                      "setUnknowns: the shape of the array (" +
                      std::to_string(array.shape(0)) + ", " +
                      std::to_string(array.shape(1)) +
                      ") does not match the one of the unknowns (" +
                      std::to_string(n) + ", " + std::to_string(nc) + ")");
                }
                for (size_type i = 0; i != n; ++i) {
                  for (size_type c = 0; c != nc; ++c) {
                    u[by_nodes ? c * n + i : i * nc + c] = array.at(i, c);
                  }
                }
                return;
              }
              const auto seq = values.cast<std::vector<real>>();
              if (seq.size() != u.Size()) {
                throw std::invalid_argument(
                    "setUnknowns: the number of values (" +
                    std::to_string(seq.size()) +
                    ") does not match the number of unknowns (" +
                    std::to_string(u.Size()) + ")");
              }
              for (size_type i = 0; i != seq.size(); ++i) {
                u[i] = seq[i];
              }
            },
            py::arg("time_step_stage"), py::arg("values"),
            "sets the values of the unknowns at the given time step stage.\n"
            "\n"
            "`values` is either:\n"
            "- a single real number, which is assigned to all the unknowns,\n"
            "- a two-dimensional array with the same shape as the one "
            "returned by the `asNumpy` method of `getUnknowns`: the first "
            "index is the node and the second one is the component,\n"
            "- a sequence whose length matches the number of unknowns, in the "
            "order used by the finite element space: with the default "
            "ordering (`byNODES`), the values of the first component at all "
            "the nodes come first. Flattening the array returned by "
            "`asNumpy` does not give this order.\n"
            "\n"
            "This is used to set the initial state of the problem, e.g. the "
            "initial temperature field of a heat transfer problem.");

    // returns the coordinates of the degrees of freedom of the problem. The
    // returned object owns a copy of the coordinates of the nodes of the
    // mesh: for a first-order discretization, these are the locations of the
    // degrees of freedom.
    cls.def("getUnknownsCoordinates",
            [](NonLinearEvolutionProblem& self) {
              const auto fed = self.getFiniteElementDiscretization();
              return makeDofCoordinates(fed, fed.getFiniteElementCollection());
            },
            "returns the coordinates of the degrees of freedom.\n"
            "\n"
            "The returned `DofCoordinates` object owns a copy of the "
            "coordinates of the degrees of freedom: the finite element order "
            "determines how many degrees of freedom each element carries. "
            "The numpy array returned by its `asNumpy` method is indexed by "
            "the dof index first and the spatial coordinate second, "
            "consistently with `getUnknowns`.");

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

    // returns the behaviour integrator assigned to the material described by
    // the given parameter with the given identifier
    def(cls, "getBehaviourIntegrator",
        static_cast<OptionalReference<AbstractBehaviourIntegrator> (
            NonLinearEvolutionProblem::*)(mgis::Context&, const Parameter&,
                                          size_type)>(
            &NonLinearEvolutionProblem::getBehaviourIntegrator),
        py::arg("material"), py::arg("id"),
        "returns the behaviour integrator assigned to the material described "
        "by the given parameter, i.e. by its index or by its name, with the "
        "given identifier.\n"
        "\n"
        "An exception is raised if no such behaviour integrator exists.");

    // same as the overload above, the behaviour integrator being described by
    // the identifier returned by the addBehaviourIntegrator method
    def(cls, "getBehaviourIntegrator",
        static_cast<OptionalReference<AbstractBehaviourIntegrator> (
            NonLinearEvolutionProblem::*)(
            mgis::Context&, const BehaviourIntegratorIdentifier&)>(
            &NonLinearEvolutionProblem::getBehaviourIntegrator),
        py::arg("identifier"),
        "returns the behaviour integrator with the given identifier, as "
        "returned by the addBehaviourIntegrator method.\n"
        "\n"
        "An exception is raised if no such behaviour integrator exists.");

    // returns the material of the behaviour integrator assigned to the
    // material described by the given parameter with the given identifier
    def(cls, "getMaterial",
        static_cast<OptionalReference<Material> (NonLinearEvolutionProblem::*)(
            mgis::Context&, const Parameter&, size_type)>(
            &NonLinearEvolutionProblem::getMaterial),
        py::arg("material"), py::arg("id"),
        "returns the material of the behaviour integrator assigned to the "
        "material described by the given parameter, i.e. by its index or by "
        "its name, with the given identifier.\n"
        "\n"
        "An exception is raised if no such behaviour integrator exists.");

    // same as the overload above, the material being retrieved from the
    // behaviour integrator identifier returned by the addBehaviourIntegrator
    // method
    def(cls, "getMaterial",
        static_cast<OptionalReference<Material> (NonLinearEvolutionProblem::*)(
            mgis::Context&, const BehaviourIntegratorIdentifier&)>(
            &NonLinearEvolutionProblem::getMaterial),
        py::arg("identifier"),
        "returns the material of the behaviour integrator with the given "
        "identifier, as returned by the addBehaviourIntegrator method.\n"
        "\n"
        "An exception is raised if no such behaviour integrator exists.");

  }  // end of declareNonLinearEvolutionProblem

}  // end of namespace mfem_mgis::python
