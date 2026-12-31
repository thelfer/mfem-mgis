/*!
 * \file   Coupling.cxx
 * \brief  this file declares the python bindings of the coupling machinery:
 * `TimeStep`, `ComputeNextStateOutput`, `MeshDiscretization`,
 * `AbstractCouplingItem`, `Provider`, `AbstractModel`,
 * `AbstractCouplingScheme`, `AbstractPostProcessing` and `PhysicalSystem`
 *
 * The abstract classes are registered with pybind11 trampoline classes so
 * that they can be implemented on the python side: a python class deriving
 * from an exposed abstract class can be instantiated and passed to the C++
 * library, the virtual calls being redirected to the python overrides. The
 * classes are registered with a `std::shared_ptr` holder so that python
 * instances can be passed to the C++ functions taking shared pointers.
 *
 * The methods whose signature involves types that are not exposed, e.g. the
 * log stream of type `std::ostream`, the dependency machinery of the
 * `Provider` class or the convergence criteria of the coupling schemes, are
 * stubbed in the trampolines: they cannot be overridden from python. The
 * trampolines whose exceptions can be reported through an execution context
 * are `noexcept`: the exceptions raised by the python overrides are caught
 * and reported through the context, so that they never cross a `noexcept`
 * boundary. The trampolines returning a value that cannot be defaulted, e.g.
 * a mesh discretization, are not `noexcept`: the exceptions raised by the
 * python overrides propagate to the callers, which are `noexcept` and shall
 * contain them and report them through the execution context.
 *
 * `PhysicalSystem` is built from a dictionary of parameters, from which the
 * mesh discretization is created on the fly, like the non linear evolution
 * problems.
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/AbstractCouplingItem.hxx"
#include "MFEMMGIS/AbstractCouplingScheme.hxx"
#include "MFEMMGIS/AbstractCouplingSchemeConvergenceCriterion.hxx"
#include "MFEMMGIS/AbstractModel.hxx"
#include "MFEMMGIS/ComputeNextStateOutput.hxx"
#include "MFEMMGIS/DofCoordinates.hxx"
#include "MFEMMGIS/FiniteElementSpacesManager.hxx"
#include "MFEMMGIS/FirstIterationConvergenceCriterion.hxx"
#include "MFEMMGIS/IterativeCouplingScheme.hxx"
#include "MFEMMGIS/L2ProjectionModel.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/ModelBase.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearModel.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/PostProcessing/AbstractPostProcessing.hxx"
#include "MFEMMGIS/Provider.hxx"
#include "MFEMMGIS/PythonBindings.hxx"
#include "MFEMMGIS/StationaryResultConvergenceCriterion.hxx"
#include "MFEMMGIS/TimeStep.hxx"

namespace py = pybind11;

namespace pybind11::detail {

  /*!
   * \brief type caster used to expose the `ComputeNextStateOutput` structure
   *
   * A `ComputeNextStateOutput` is a `Parameters`: it is converted to and from
   * a python dictionary.
   */
  template <>
  struct type_caster<mfem_mgis::ComputeNextStateOutput> {
    PYBIND11_TYPE_CASTER(mfem_mgis::ComputeNextStateOutput, const_name("dict"));

    bool load(handle src, bool) {
      auto params =
          mfem_mgis::python::detail::parameters_from_python(src, false);
      if (!params) {
        return false;
      }
      // a ComputeNextStateOutput is default constructed and then assigned the
      // parsed parameters: it derives from Parameters
      mfem_mgis::ComputeNextStateOutput out;
      out = std::move(*params);
      value = std::move(out);
      return true;
    }

    static handle cast(const mfem_mgis::ComputeNextStateOutput& src,
                       return_value_policy,
                       handle) {
      return mfem_mgis::python::detail::parameters_to_python(src).release();
    }
  };  // end of type_caster<ComputeNextStateOutput>

  /*!
   * \brief type caster of the shared pointers to the interfaces which can be
   * implemented on the python side
   *
   * The overrides of a python class are lost when the python object is
   * destroyed, even if the C++ object is still alive. The pointer given to the
   * library thus holds a reference to the python object.
   *
   * \tparam T: type of the interface
   */
  template <typename T>
  struct PythonImplementationCaster
      : copyable_holder_caster<T, std::shared_ptr<T>> {
    /*!
     * \brief convert a python object
     * \return true on success
     * \param[in] src: python object
     * \param[in] convert: allow implicit conversions
     */
    bool load(handle src, bool convert) {
      using Base = copyable_holder_caster<T, std::shared_ptr<T>>;
      if (!Base::load(src, convert)) {
        return false;
      }
      // the member storing the shared pointer to the C++ object is named
      // `holder` in pybind11 2 and `shared_ptr_storage` in pybind11 3, where
      // the specialization of copyable_holder_caster supporting smart holders
      // replaced it
#if PYBIND11_VERSION_MAJOR >= 3
      auto &storage = this->shared_ptr_storage;
#else
      auto &storage = this->holder;
#endif
      if (storage.get() == nullptr) {
        return true;
      }
      auto* const type = Py_TYPE(src.ptr());
      const auto& types = all_type_info(type);
      if ((types.size() == 1) && (types[0]->type == type)) {
        // this object is not an instance of a class defined on the python side
        return true;
      }
      auto object =
          std::shared_ptr<PyObject>(src.inc_ref().ptr(), [](PyObject* const o) {
            if (Py_IsInitialized() != 0) {
              gil_scoped_acquire gil;
              Py_DECREF(o);
            }
          });
      storage = std::shared_ptr<T>(std::move(object), storage.get());
      return true;
    }
  };  // end of struct PythonImplementationCaster

  //! \brief specialisation for coupling items
  template <>
  struct type_caster<std::shared_ptr<mfem_mgis::AbstractCouplingItem>>
      : PythonImplementationCaster<mfem_mgis::AbstractCouplingItem> {};
  //! \brief specialisation for models
  template <>
  struct type_caster<std::shared_ptr<mfem_mgis::AbstractModel>>
      : PythonImplementationCaster<mfem_mgis::AbstractModel> {};
  //! \brief specialisation for coupling schemes
  template <>
  struct type_caster<std::shared_ptr<mfem_mgis::AbstractCouplingScheme>>
      : PythonImplementationCaster<mfem_mgis::AbstractCouplingScheme> {};
  //! \brief specialisation for post-processings
  template <>
  struct type_caster<std::shared_ptr<mfem_mgis::AbstractPostProcessing>>
      : PythonImplementationCaster<mfem_mgis::AbstractPostProcessing> {};

}  // end of namespace pybind11::detail

namespace mfem_mgis::python {

  /* anonymous namespace: the file-local entities are class templates (the
   * trampolines), which cannot be marked static as mandated by the coding
   * guidelines */
  namespace {

    //! \brief return type of the `computeNextState` method
    using ComputeNextStateResult =
        std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>;

    /*!
     * \brief casts an execution context to a python object
     * \param[in] ctx: execution context
     * \return the python object wrapping the context
     *
     * The context is passed to the python overrides as a borrowed reference:
     * it is valid for the duration of the call only. Casting it with the
     * default policy would fail, since the contexts created internally by
     * the bindings are not copyable and are not registered on the python
     * side.
     */
    inline py::object context_to_python(Context& ctx) {
      return py::cast(ctx, py::return_value_policy::reference);
    }

    /*!
     * \brief trampoline for `AbstractCouplingItem`
     * \tparam Base: class being trampolined
     *
     * The virtual methods of `AbstractCouplingItem` are redirected to the
     * python side. The methods dealing with the log stream are stubbed:
     * `std::ostream` is not exposed. The verbosity level is stored in the
     * trampoline: the coupling schemes set it and the items read it, so
     * there is no reason to involve the python side.
     *
     * The methods whose exception cannot be defaulted, e.g. a mesh
     * discretization, let the exceptions raised by the python overrides
     * propagate: see the comments in each method.
     */
    template <class Base>
    struct PyAbstractCouplingItem : Base {
      //! \brief verbosity level
      VerbosityLevel verbosity = getDefaultVerbosityLevel();

      void setName(std::string_view n) noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: the name is left unchanged
        try {
          PYBIND11_OVERRIDE_PURE(void, Base, setName, n);
        } catch (...) {
        }
      }
      std::string getName() const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty name is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::string, Base, getName, );
        } catch (...) {
        }
        return {};
      }
      MeshDiscretization getMeshDiscretization() const override {
        // the exception raised by the python override propagates to the
        // caller: the noexcept callers, e.g.
        // CouplingSchemeBase::addCouplingItem, contain it and report it
        // through the execution context
        PYBIND11_OVERRIDE_PURE(MeshDiscretization, Base,
                               getMeshDiscretization, );
      }
      FiniteElementSpacesManager getFiniteElementSpacesManager()
          const override {
        // the exception raised by the python override propagates to the
        // caller, which contains it
        PYBIND11_OVERRIDE_PURE(FiniteElementSpacesManager, Base,
                               getFiniteElementSpacesManager, );
      }
      bool checkCompatibility(
          Context& ctx, const FiniteElementSpacesManager& manager)
          const noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, checkCompatibility,
                                 context_to_python(ctx), manager);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      std::vector<std::string> getLocations() const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty list is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::vector<std::string>, Base,
                                 getLocations, );
        } catch (...) {
        }
        return {};
      }
      VerbosityLevel getVerbosityLevel() const noexcept override {
        return this->verbosity;
      }
      void setLogStream(std::shared_ptr<std::ostream>) noexcept override {
        // stubbed: std::ostream is not exposed
      }
      std::shared_ptr<std::ostream> getLogStreamPointer() noexcept override {
        // stubbed: std::ostream is not exposed
        return nullptr;
      }
      void setVerbosityLevel(const VerbosityLevel l) noexcept override {
        this->verbosity = l;
      }
      std::optional<std::string> describe(
          Context& ctx,
          const bool b,
          const Parameters& params) const noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(std::optional<std::string>, Base, describe,
                                 context_to_python(ctx), b, params);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return {};
      }
      bool performInitializationTasksAtTheBeginningOfTheTimeStep(
          Context& ctx, const TimeStep& ts) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(
              bool, Base, performInitializationTasksAtTheBeginningOfTheTimeStep,
              context_to_python(ctx), ts);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      std::optional<real> getNextTimeIncrement(
          Context& ctx, const real t, const real te) const noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(std::optional<real>, Base,
                                 getNextTimeIncrement, context_to_python(ctx),
                                 t, te);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return {};
      }
      ComputeNextStateResult computeNextState(
          Context& ctx, const TimeStep& ts) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(ComputeNextStateResult, Base, computeNextState,
                                 context_to_python(ctx), ts);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return {ExitStatus::unrecoverableError, {}};
      }
      bool executeInitialPostProcessingTasks(Context& ctx,
                                             const real t) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, executeInitialPostProcessingTasks,
                                 context_to_python(ctx), t);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool executePostProcessingTasks(Context& ctx,
                                      const TimeStep& ts,
                                      const bool b) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, executePostProcessingTasks,
                                 context_to_python(ctx), ts, b);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool update(Context& ctx) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, update, context_to_python(ctx));
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool revert(Context& ctx) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, revert, context_to_python(ctx));
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
    };  // end of PyAbstractCouplingItem

    /*!
     * \brief trampoline for `Provider`
     * \tparam Base: class being trampolined
     *
     * `getIdentifier` is redirected to the python side. The dependency
     * machinery, which involves types that are not exposed, is stubbed.
     */
    template <class Base>
    struct PyProvider : Base {
      std::string getIdentifier() const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty identifier is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::string, Base, getIdentifier, );
        } catch (...) {
        }
        return {};
      }
      bool analyseDependency(Context&,
                             DependenciesManager&,
                             const QPDependency&,
                             const TimeStepStage) const noexcept override {
        // stubbed: the dependency machinery is not exposed
        return false;
      }
      bool resolveDependency(Context&,
                             QPEvaluatorsFactory&,
                             const QPDependency&,
                             const TimeStepStage) const noexcept override {
        // stubbed: the dependency machinery is not exposed
        return false;
      }
    };  // end of PyProvider

    /*!
     * \brief trampoline for `AbstractModel`
     * \tparam Base: class being trampolined
     *
     * This trampoline derives from the trampoline of `AbstractCouplingItem`
     * only: deriving also from the trampoline of `Provider` would create
     * two copies of the `Provider` base, since `AbstractModel` already
     * inherits from it. The virtual methods of `Provider` are therefore
     * overridden here.
     */
    template <class Base>
    struct PyAbstractModel : PyAbstractCouplingItem<Base> {
      std::string getIdentifier() const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty identifier is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::string, Provider, getIdentifier, );
        } catch (...) {
        }
        return {};
      }
      bool analyseDependency(Context&,
                             DependenciesManager&,
                             const QPDependency&,
                             const TimeStepStage) const noexcept override {
        // stubbed: the dependency machinery is not exposed
        return false;
      }
      bool resolveDependency(Context&,
                             QPEvaluatorsFactory&,
                             const QPDependency&,
                             const TimeStepStage) const noexcept override {
        // stubbed: the dependency machinery is not exposed
        return false;
      }
      bool addPostProcessing(Context& ctx,
                             std::string_view n,
                             const Parameters& params) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, addPostProcessing,
                                 context_to_python(ctx), n, params);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      std::vector<std::string> getAvailablePostProcessings()
          const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty list is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::vector<std::string>, Base,
                                 getAvailablePostProcessings, );
        } catch (...) {
        }
        return {};
      }
    };  // end of PyAbstractModel

    /*!
     * \brief trampoline for `AbstractCouplingScheme`
     * \tparam Base: class being trampolined
     */
    template <class Base>
    struct PyAbstractCouplingScheme : PyAbstractCouplingItem<Base> {
      std::vector<const Provider*> getProviders() noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty list is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::vector<const Provider*>, Base,
                                 getProviders, );
        } catch (...) {
        }
        return {};
      }
      bool addCouplingItem(
          Context& ctx,
          std::shared_ptr<AbstractCouplingItem> i) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, addCouplingItem,
                                 context_to_python(ctx), i);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool addModel(Context& ctx,
                    std::shared_ptr<AbstractModel> m) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, addModel, context_to_python(ctx),
                                 m);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool addModel(
          Context& ctx,
          std::shared_ptr<NonLinearEvolutionProblem> m) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, Base, addModel, context_to_python(ctx),
                                 m);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool addConvergenceCriterion(
          Context&,
          std::shared_ptr<AbstractCouplingSchemeConvergenceCriterion>) noexcept
          override {
        // stubbed: the convergence criterion is not exposed
        return false;
      }
    };  // end of PyAbstractCouplingScheme

    /*!
     * \brief trampoline for `AbstractPostProcessing`
     *
     * The methods returning a reference to the physical system let the
     * exceptions raised by the python overrides propagate: no default
     * physical system can be returned, so the exceptions are contained by
     * the callers, which are noexcept and shall report them through the
     * execution context.
     */
    struct PyAbstractPostProcessing : AbstractPostProcessing {
      std::string getName() const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: an empty name is returned
        try {
          PYBIND11_OVERRIDE_PURE(std::string, AbstractPostProcessing,
                                 getName, );
        } catch (...) {
        }
        return {};
      }
      PhysicalSystem& getPhysicalSystem() override {
        PYBIND11_OVERRIDE_PURE(PhysicalSystem&, AbstractPostProcessing,
                               getPhysicalSystem, );
      }
      const PhysicalSystem& getPhysicalSystem() const override {
        PYBIND11_OVERRIDE_PURE(const PhysicalSystem&, AbstractPostProcessing,
                               getPhysicalSystem, );
      }
      bool hasExecuteInitialPostProcessingTasksAlreadyBeenCalled()
          const noexcept override {
        // the exception raised by the python override cannot be reported
        // through a context: false is returned
        try {
          PYBIND11_OVERRIDE_PURE(
              bool, AbstractPostProcessing,
              hasExecuteInitialPostProcessingTasksAlreadyBeenCalled, );
        } catch (...) {
        }
        return false;
      }
      bool executeInitialPostProcessingTasks(Context& ctx,
                                             const real t) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, AbstractPostProcessing,
                                 executeInitialPostProcessingTasks,
                                 context_to_python(ctx), t);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
      bool executePostProcessingTasks(Context& ctx,
                                      const TimeStep& ts,
                                      const bool b) noexcept override {
        try {
          PYBIND11_OVERRIDE_PURE(bool, AbstractPostProcessing,
                                 executePostProcessingTasks,
                                 context_to_python(ctx), ts, b);
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
        }
        return false;
      }
    };  // end of PyAbstractPostProcessing

  }  // end of anonymous namespace

  void declareCoupling(py::module_& m) {
    // the description of a time step
    py::class_<TimeStep> ts{m, "TimeStep"};
    ts.doc() = "description of a time step: `begin`, `end` and `dt`";
    ts.def(py::init<>())
        .def(py::init([](real begin, real end, real dt) {
               TimeStep t;
               t.begin = begin;
               t.end = end;
               t.dt = dt;
               return t;
             }),
             py::arg("begin"), py::arg("end"), py::arg("dt"))
        .def_readwrite("begin", &TimeStep::begin)
        .def_readwrite("end", &TimeStep::end)
        .def_readwrite("dt", &TimeStep::dt);

    // the mesh discretization: exposed as an opaque type, sufficient to pass
    // it through the trampoline of `AbstractCouplingItem`
    py::class_<MeshDiscretization> md{m, "MeshDiscretization"};
    md.doc() = "the mesh discretization, not yet exposed";

    // the finite element spaces manager: exposed as an opaque type, so that
    // the problems and the models can be built on top of the manager of a
    // physical system
    py::class_<FiniteElementSpacesManager> fesm{m,
                                                "FiniteElementSpacesManager"};
    fesm.doc() =
        "the manager of the finite element spaces, not exposed.\n"
        "\n"
        "Instances of this class are returned by "
        "`PhysicalSystem.getFiniteElementSpacesManager`: the finite element "
        "discretizations of the problems and of the models composing a "
        "physical system shall be built on top of this manager.";

    // the physical system: the type is registered before the post-processing
    // so that `AbstractPostProcessing::getPhysicalSystem` can be bound; the
    // methods of the physical system are declared afterwards
    py::class_<PhysicalSystem> ps{m, "PhysicalSystem"};
    ps.doc() =
        "the physical system, which gathers all the information required to "
        "describe the evolution of a physical system over a time step.\n"
        "\n"
        "The physical system is initialized from a dictionary of parameters "
        "used to build the underlying mesh discretization, like the non "
        "linear evolution problems. The coupling scheme and the models are "
        "set with `setCouplingScheme` and `setModel`, which accept python "
        "implementations of `AbstractCouplingScheme` and `AbstractModel`. "
        "Post-processings are added with `addPostProcessing`.\n"
        "\n"
        "The python implementations are kept alive by the physical system.";

    // the abstract coupling item: base of the models and of the coupling
    // schemes. The methods dealing with the log stream are stubbed
    py::class_<AbstractCouplingItem,
               PyAbstractCouplingItem<AbstractCouplingItem>,
               std::shared_ptr<AbstractCouplingItem>>
        aci{m, "AbstractCouplingItem"};
    aci.doc() =
        "interface of all coupling items, i.e. objects that can be added to "
        "a coupling scheme.\n"
        "\n"
        "This class can be implemented on the python side. The methods "
        "dealing with the log stream are stubbed: `std::ostream` is not "
        "exposed.";
    aci.def(py::init<>())
        .def("setName", &AbstractCouplingItem::setName, py::arg("name"))
        .def("getName", &AbstractCouplingItem::getName)
        .def("getMeshDiscretization",
             &AbstractCouplingItem::getMeshDiscretization)
        .def("getFiniteElementSpacesManager",
             &AbstractCouplingItem::getFiniteElementSpacesManager)
        .def("getLocations", &AbstractCouplingItem::getLocations)
        .def("getVerbosityLevel", &AbstractCouplingItem::getVerbosityLevel)
        .def("setVerbosityLevel", &AbstractCouplingItem::setVerbosityLevel,
             py::arg("level"));
    def(aci, "checkCompatibility",
        &AbstractCouplingItem::checkCompatibility, py::arg("manager"));
    def(aci, "describe", &AbstractCouplingItem::describe, py::arg("b"),
        py::arg("parameters"));
    def(aci, "performInitializationTasksAtTheBeginningOfTheTimeStep",
        &AbstractCouplingItem::
            performInitializationTasksAtTheBeginningOfTheTimeStep,
        py::arg("timestep"));
    // the misspelled name was part of the python API: it is kept as an alias
    def(aci, "performInitializationTaksAtTheBeginningOfTheTimeStep",
        &AbstractCouplingItem::
            performInitializationTasksAtTheBeginningOfTheTimeStep,
        py::arg("timestep"));
    def(aci, "getNextTimeIncrement",
        &AbstractCouplingItem::getNextTimeIncrement, py::arg("t"),
        py::arg("te"));
    def(aci, "computeNextState", &AbstractCouplingItem::computeNextState,
        py::arg("timestep"));
    def(aci, "executeInitialPostProcessingTasks",
        &AbstractCouplingItem::executeInitialPostProcessingTasks, py::arg("t"));
    def(aci, "executePostProcessingTasks",
        &AbstractCouplingItem::executePostProcessingTasks, py::arg("timestep"),
        py::arg("is_post_processing_required"));
    def(aci, "update", &AbstractCouplingItem::update);
    def(aci, "revert", &AbstractCouplingItem::revert);

    // the provider: base of the models able to resolve dependencies. The
    // dependency machinery is stubbed
    py::class_<Provider, PyProvider<Provider>, std::shared_ptr<Provider>>
        provider{m, "Provider"};
    provider.doc() =
        "an object able to resolve a dependency.\n"
        "\n"
        "The dependency machinery is stubbed: it is not exposed.";
    provider.def(py::init<>()).def("getIdentifier", &Provider::getIdentifier);

    // the abstract model. The dependency machinery inherited from `Provider`
    // is stubbed
    py::class_<AbstractModel, PyAbstractModel<AbstractModel>,
               AbstractCouplingItem, Provider, std::shared_ptr<AbstractModel>>
        am{m, "AbstractModel"};
    am.doc() =
        "an abstract class for models.\n"
        "\n"
        "This class can be implemented on the python side. The dependency "
        "machinery inherited from `Provider` is stubbed.";
    am.def(py::init<>())
        .def("getAvailablePostProcessings",
             &AbstractModel::getAvailablePostProcessings);
    def(am, "addPostProcessing", &AbstractModel::addPostProcessing,
        py::arg("name"), py::arg("params"));

    // the base of the concrete models: it is registered so that the concrete
    // models can be registered with `AbstractModel` as a base. It cannot be
    // implemented on the python side: no trampoline is provided
    py::class_<ModelBase, AbstractModel, std::shared_ptr<ModelBase>>
        mb{m, "ModelBase"};
    mb.doc() = "the base of the concrete models, not exposed";

    // a model wrapping a non linear evolution problem. The problem is kept
    // alive by the model: the python side may drop its own reference
    py::class_<NonLinearModel, ModelBase, std::shared_ptr<NonLinearModel>>
        nlm{m, "NonLinearModel"};
    nlm.doc() =
        "a model wrapping a non linear evolution problem.\n"
        "\n"
        "Such a model is automatically built by the "
        "`addModel` method of the coupling schemes when a non linear "
        "evolution problem is added: there is usually no need to build it "
        "explicitly.";
    nlm.def(py::init([](std::shared_ptr<NonLinearEvolutionProblem> p) {
              mgis::Context ctx;
              return std::make_shared<NonLinearModel>(ctx, p);
            }),
            py::arg("problem"),
            "initializes the model from a non linear evolution problem");
    nlm.def(py::init([](mgis::Context &ctx,
                        std::shared_ptr<NonLinearEvolutionProblem> p) {
              return std::make_shared<NonLinearModel>(ctx, p);
            }),
            py::arg("ctx"), py::arg("problem"),
            "initializes the model from a non linear evolution problem and an "
            "explicit context");
    nlm.def("getProblem", &NonLinearModel::getProblemPointer,
            "returns the wrapped non linear evolution problem");

    // the L2 projection model: it projects an internal state variable of a
    // material and stores the result in an external state variable of the
    // same material. The problem is kept alive by the model
    py::class_<L2ProjectionModel, ModelBase, std::shared_ptr<L2ProjectionModel>>
        lpm{m, "L2ProjectionModel"};
    lpm.doc() =
        "a model that computes the L2 projection of an internal state "
        "variable of a material and stores the result in an external state "
        "variable of the same material.\n"
        "\n"
        "If the `CharacteristicLength` parameter is set, the projection is an "
        "implicit gradient regularization: for a scalar function $f$, the "
        "projected field $\\bar{f}$ solves $\\bar{f}-l^2\\cdot\\Delta\\bar{f}=f$.\n"
        "\n"
        "The parameters are:\n"
        "\n"
        "- `Material` (str): name or identifier of the material;\n"
        "- `SourceVariable` (str): name of the internal state variable to be "
        "projected;\n"
        "- `TargetVariable` (str): name of the external state variable "
        "receiving the projected field;\n"
        "- `CharacteristicLength` (float, optional): characteristic length of "
        "the implicit gradient regularization;\n"
        "- `LinearSolver` (str, optional): name of the linear solver, "
        "`CGSolver` by default;\n"
        "- `LinearSolverParameters` (dict, optional): parameters passed to the "
        "linear solver.\n"
        "\n"
        "The model is a coupling item: it shall be added to a coupling scheme "
        "after the model providing the source internal state variable. The "
        "output of `computeNextState` holds the projected field under the "
        "`Field` key, e.g. for use with "
        "`StationaryResultConvergenceCriterion`.\n"
        "\n"
        "The problem is kept alive by the model: the python side may drop its "
        "own reference. Only sequential computations are supported.";
    lpm.def(py::init([](std::shared_ptr<NonLinearEvolutionProblem> p,
                        const Parameters& params) {
              mgis::Context ctx;
              return std::make_shared<L2ProjectionModel>(ctx, p, params);
            }),
            py::arg("problem"), py::arg("params"),
            "initializes the model from a non linear evolution problem and a "
            "dictionary of parameters");
    lpm.def(py::init([](mgis::Context& ctx,
                        std::shared_ptr<NonLinearEvolutionProblem> p,
                        const Parameters& params) {
              return std::make_shared<L2ProjectionModel>(ctx, p, params);
            }),
            py::arg("ctx"), py::arg("problem"), py::arg("params"),
            "initializes the model from a non linear evolution problem, a "
            "dictionary of parameters and an explicit context");
    lpm.def(py::init([](std::shared_ptr<NonLinearEvolutionProblem> p,
                        py::kwargs kwargs) {
              auto params = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_shared<L2ProjectionModel>(ctx, p, params);
            }),
            py::arg("problem"),
            "initializes the model from a non linear evolution problem and "
            "keyword arguments");
    lpm.def(py::init([](mgis::Context& ctx,
                        std::shared_ptr<NonLinearEvolutionProblem> p,
                        py::kwargs kwargs) {
              auto params = detail::convertKwargsToParameters(kwargs);
              return std::make_shared<L2ProjectionModel>(ctx, p, params);
            }),
            py::arg("ctx"), py::arg("problem"),
            "initializes the model from a non linear evolution problem, "
            "keyword arguments and an explicit context");

    // the abstract coupling scheme. Adding a convergence criterion is stubbed:
    // the criterion is not exposed
    py::class_<AbstractCouplingScheme,
               PyAbstractCouplingScheme<AbstractCouplingScheme>,
               AbstractCouplingItem, std::shared_ptr<AbstractCouplingScheme>>
        acs{m, "AbstractCouplingScheme"};
    acs.doc() =
        "interface of all coupling schemes.\n"
        "\n"
        "This class can be implemented on the python side. Adding a "
        "convergence criterion is stubbed: the criterion is not exposed.";
    acs.def(py::init<>())
        .def("getProviders", &AbstractCouplingScheme::getProviders,
             py::return_value_policy::reference_internal);
    def(acs, "addCouplingItem", &AbstractCouplingScheme::addCouplingItem,
        py::arg("item"));
    def(acs, "addModel",
        py::overload_cast<Context&, std::shared_ptr<AbstractModel>>(
            &AbstractCouplingScheme::addModel),
        py::arg("model"));
    def(acs, "addModel",
        py::overload_cast<Context&, std::shared_ptr<NonLinearEvolutionProblem>>(
            &AbstractCouplingScheme::addModel),
        py::arg("model"));

    // the interface of the convergence criteria of the coupling schemes: it
    // is registered so that the concrete criteria can be passed to
    // `addConvergenceCriterion`. It cannot be implemented on the python
    // side: no trampoline is provided
    py::class_<AbstractCouplingSchemeConvergenceCriterion,
               std::shared_ptr<AbstractCouplingSchemeConvergenceCriterion>>
        cc{m, "AbstractCouplingSchemeConvergenceCriterion"};
    cc.doc() =
        "the interface of the convergence criteria of the coupling schemes, "
        "not exposed";

    // a criterion checking that every coupling item converged at the first
    // iteration
    py::class_<FirstIterationConvergenceCriterion,
               AbstractCouplingSchemeConvergenceCriterion,
               std::shared_ptr<FirstIterationConvergenceCriterion>>
        fir{m, "FirstIterationConvergenceCriterion"};
    fir.doc() =
        "a convergence criterion which checks that every coupling item "
        "converged at the first iteration";
    fir.def(py::init<>());

    // a criterion checking that the values provided by the coupling items are
    // stationary
    py::class_<StationaryResultConvergenceCriterion,
               AbstractCouplingSchemeConvergenceCriterion,
               std::shared_ptr<StationaryResultConvergenceCriterion>>
        src{m, "StationaryResultConvergenceCriterion"};
    src.doc() =
        "a convergence criterion which checks that the values provided by the "
        "coupling items are stationary, i.e. that the maximum absolute "
        "difference between the values provided at two consecutive iterations "
        "of the coupling scheme is smaller than a given tolerance.\n"
        "\n"
        "The parameters are:\n"
        "\n"
        "- `Tolerance` (float, required): maximum accepted absolute "
        "difference;\n"
        "- `Item` (str, optional): name of the coupling item providing the "
        "compared values; all the items providing the key are compared if "
        "this parameter is not set;\n"
        "- `Key` (str, optional): key holding the compared values in the "
        "output of the coupling items, `Field` by default.\n"
        "\n"
        "The first iteration of a time step initializes the comparison: the "
        "criterion is satisfied as soon as two consecutive iterations provide "
        "the same values.";
    src.def(py::init([](const Parameters &p) {
              mgis::Context ctx;
              return std::make_shared<StationaryResultConvergenceCriterion>(ctx, p);
            }),
            py::arg("params"),
            "initializes the criterion from a dictionary of parameters");
    src.def(py::init([](mgis::Context &ctx,
                        const Parameters &p) {
              return std::make_shared<StationaryResultConvergenceCriterion>(ctx, p);
            }),
            py::arg("ctx"), py::arg("params"),
            "initializes the criterion from a dictionary of parameters and an "
            "explicit context");
    src.def(py::init([](py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return std::make_shared<StationaryResultConvergenceCriterion>(ctx, p);
            }),
            "initializes the criterion from keyword arguments");
    src.def(py::init([](mgis::Context &ctx,
                        py::kwargs kwargs) {
              auto p = detail::convertKwargsToParameters(kwargs);
              return std::make_shared<StationaryResultConvergenceCriterion>(ctx, p);
            }),
            py::arg("ctx"),
            "initializes the criterion from keyword arguments and an explicit "
            "context");

    // the coupling scheme calling all coupling items until all convergence
    // criteria are satisfied. Adding a convergence criterion is implemented
    // here: the stub of the abstract class is shadowed
    py::class_<IterativeCouplingScheme, AbstractCouplingScheme,
               std::shared_ptr<IterativeCouplingScheme>>
        ics{m, "IterativeCouplingScheme"};
    ics.doc() =
        "a coupling scheme calling all coupling items until all convergence "
        "criteria are satisfied or the maximum number of iterations is "
        "reached.\n"
        "\n"
        "The scheme is initialized from the finite element spaces manager of "
        "the physical system it is assigned to. The maximum number of coupling "
        "iterations is set with `setMaximumNumberOfIterations` (1 by default) "
        "and at least one convergence criterion shall be added with "
        "`addConvergenceCriterion`.";
    ics.def(py::init([](FiniteElementSpacesManager &manager) {
              mgis::Context ctx;
              return std::make_shared<IterativeCouplingScheme>(ctx, manager);
            }),
            py::arg("manager"),
            "initializes the scheme from a finite element spaces manager");
    ics.def(py::init([](mgis::Context &ctx,
                        FiniteElementSpacesManager &manager) {
              return std::make_shared<IterativeCouplingScheme>(ctx, manager);
            }),
            py::arg("ctx"), py::arg("manager"),
            "initializes the scheme from a finite element spaces manager and "
            "an explicit context");
    def(ics, "setMaximumNumberOfIterations",
        &IterativeCouplingScheme::setMaximumNumberOfIterations, py::arg("n"),
        "sets the maximum number of coupling iterations");
    def(ics, "addConvergenceCriterion",
        &IterativeCouplingScheme::addConvergenceCriterion,
        py::arg("criterion"),
        "adds a convergence criterion to the scheme");

    // the abstract post-processing
    py::class_<AbstractPostProcessing, PyAbstractPostProcessing,
               std::shared_ptr<AbstractPostProcessing>>
        app{m, "AbstractPostProcessing"};
    app.doc() =
        "an abstract class describing a post-processing.\n"
        "\n"
        "This class can be implemented on the python side.";
    app.def(py::init<>())
        .def("getName", &AbstractPostProcessing::getName)
        .def(
            "getPhysicalSystem",
            static_cast<PhysicalSystem& (AbstractPostProcessing::*)()>(
                &AbstractPostProcessing::getPhysicalSystem))
        .def("hasExecuteInitialPostProcessingTasksAlreadyBeenCalled",
             &AbstractPostProcessing::
                 hasExecuteInitialPostProcessingTasksAlreadyBeenCalled);
    def(app, "executeInitialPostProcessingTasks",
        &AbstractPostProcessing::executeInitialPostProcessingTasks,
        py::arg("t"));
    def(app, "executePostProcessingTasks",
        &AbstractPostProcessing::executePostProcessingTasks,
        py::arg("timestep"), py::arg("is_post_processing_required"));

    // constructors of the physical system: the mesh discretization and the
    // finite element spaces manager are built from the parameters
    ps.def(py::init([](const Parameters& p) {
             mgis::Context ctx;
             return std::make_unique<PhysicalSystem>(ctx, p);
           }),
           py::arg("params"),
           "initializes the physical system from a dictionary of parameters");
    ps.def(py::init(
               [](mgis::Context& ctx, const Parameters& p) {
                 return std::make_unique<PhysicalSystem>(ctx, p);
               }),
           py::arg("ctx"), py::arg("params"),
           "initializes the physical system from a dictionary of parameters "
           "and an explicit context");
    ps.def(py::init([](py::kwargs kwargs) {
             auto p = detail::convertKwargsToParameters(kwargs);
             mgis::Context ctx;
             return std::make_unique<PhysicalSystem>(ctx, p);
           }),
           "initializes the physical system from keyword arguments");
    ps.def(
        py::init([](mgis::Context& ctx, py::kwargs kwargs) {
          auto p = detail::convertKwargsToParameters(kwargs);
          return std::make_unique<PhysicalSystem>(ctx, p);
        }),
        "initializes the physical system from keyword arguments and an "
        "explicit context");

    // methods of the physical system
    def(ps, "describe", &PhysicalSystem::describe, py::arg("b"),
        py::arg("parameters"));
    ps.def("getMeshDiscretization", &PhysicalSystem::getMeshDiscretization);
    ps.def("getFiniteElementSpacesManager",
           &PhysicalSystem::getFiniteElementSpacesManager);
    ps.def("getUnknownsCoordinates",
           [](PhysicalSystem& self) {
             const auto manager = self.getFiniteElementSpacesManager();
             return makeDofCoordinates(manager.getMeshDiscretization(),
                                       manager.getFiniteElementCollection());
           },
           "returns the coordinates of the degrees of freedom.\n"
           "\n"
           "The returned `DofCoordinates` object owns a copy of the "
           "coordinates of the degrees of freedom: the finite element order "
           "determines how many degrees of freedom each element carries. "
           "The numpy array returned by its `asNumpy` method is indexed by "
           "the dof index first and the spatial coordinate second. Since "
           "everything depends on the same finite element spaces manager, "
           "these are the coordinates returned by the `getUnknownsCoordinates` "
           "method of the problems built on the manager of the physical "
           "system.");
    ps.def("isCouplingSchemeDefined", &PhysicalSystem::isCouplingSchemeDefined);
    def(ps, "setCouplingScheme", &PhysicalSystem::setCouplingScheme,
        py::arg("scheme"));
    def(ps, "setModel", &PhysicalSystem::setModel, py::arg("model"));
    def(ps, "addPostProcessing",
        py::overload_cast<Context&, std::shared_ptr<AbstractPostProcessing>>(
            &PhysicalSystem::addPostProcessing),
        py::arg("post_processing"));
    def(ps, "updateLoadingsAtTheBeginningOfTheTimeStep",
        &PhysicalSystem::updateLoadingsAtTheBeginningOfTheTimeStep,
        py::arg("timestep"));
    def(ps, "performInitializationTasksAtTheBeginningOfTheTimeStep",
        &PhysicalSystem::performInitializationTasksAtTheBeginningOfTheTimeStep,
        py::arg("timestep"));
    // the misspelled name was part of the python API: it is kept as an alias
    def(ps, "performInitializationTaksAtTheBeginningOfTheTimeStep",
        &PhysicalSystem::performInitializationTasksAtTheBeginningOfTheTimeStep,
        py::arg("timestep"));
    def(ps, "getNextTimeIncrement", &PhysicalSystem::getNextTimeIncrement,
        py::arg("t"), py::arg("te"));
    def(ps, "computeNextState", &PhysicalSystem::computeNextState,
        py::arg("timestep"));
    def(ps, "executeInitialPostProcessingTasks",
        &PhysicalSystem::executeInitialPostProcessingTasks, py::arg("t"));
    def(ps, "executePostProcessingTasks",
        &PhysicalSystem::executePostProcessingTasks, py::arg("timestep"),
        py::arg("is_post_processing_required"));
    def(ps, "update", &PhysicalSystem::update);
    def(ps, "revert", &PhysicalSystem::revert);

  }  // end of declareCoupling

}  // end of namespace mfem_mgis::python