/*!
 * \file   MFEMMGIS/PythonBindings.hxx
 * \brief  this file declares the python bindings machinery of the MFEM/MGIS
 * library.
 *
 * Most functions of the MFEM/MGIS library take an execution context as first
 * argument and return a result type carrying the information stating whether
 * the call succeeded or failed. The `def` functions declared below bind such
 * functions while hiding the context: a new context is created for each call
 * and an exception carrying the registered error messages is raised if the
 * call failed.
 *
 * The context of the MFEM/MGIS library is rich: it provides facilities to
 * control the verbosity level, the profiling and the log stream. Hence the
 * `Context` class itself is exposed to python and functions taking a context
 * can also be bound as they are, keeping the context visible. Both approaches
 * can thus be used side by side.
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PYTHON_BINDINGS_HXX
#define LIB_MFEM_MGIS_PYTHON_BINDINGS_HXX

#include <functional>
#include <stdexcept>
#include <utility>

#include <pybind11/pybind11.h>

#include "MGIS/Context.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ExitStatus.hxx"
#include "MFEMMGIS/ParameterCasters.hxx"
#include "MFEMMGIS/Parameters.hxx"

namespace mfem_mgis::python {

  /*!
   * \brief exception raised when a function ends with a recoverable error
   *
   * A recoverable error means that the caller may be able to recover from the
   * error, e.g. by reducing the time step.
   */
  struct RecoverableError : public std::runtime_error {
    using std::runtime_error::runtime_error;
    //! \brief copy constructor
    RecoverableError(const RecoverableError&) = default;
    //! \brief standard assignment
    RecoverableError& operator=(const RecoverableError&) = default;
    //! \brief move constructor
    RecoverableError(RecoverableError&&) = default;
    //! \brief move assignment
    RecoverableError& operator=(RecoverableError&&) = default;
    ~RecoverableError() noexcept override;
  };

  /*!
   * \brief exception raised when a function ends with an unrecoverable error
   *
   * An unrecoverable error means that the caller can not recover from the
   * error.
   */
  struct UnrecoverableError : public std::runtime_error {
    using std::runtime_error::runtime_error;
    //! \brief copy constructor
    UnrecoverableError(const UnrecoverableError&) = default;
    //! \brief standard assignment
    UnrecoverableError& operator=(const UnrecoverableError&) = default;
    //! \brief move constructor
    UnrecoverableError(UnrecoverableError&&) = default;
    //! \brief move assignment
    UnrecoverableError& operator=(UnrecoverableError&&) = default;
    ~UnrecoverableError() noexcept override;
  };

}  // end of namespace mfem_mgis::python

#include "MFEMMGIS/PythonBindingsInternal.hxx"

namespace mfem_mgis::python {

  /*!
   * \brief wraps a function taking an execution context as first argument
   *
   * The returned callable creates a context, calls the wrapped function and
   * checks its result. If the call failed, an exception carrying the error
   * messages registered in the context is raised. Otherwise, the value held
   * by the result is returned.
   *
   * \note this function must only be used with functions whose result type
   * is monadic (see `internal::isMonadicResult`).
   * \param[in] f: wrapped function
   */
  template <typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper(Result (*f)(mgis::Context&, Args...)) {
    return [f](Args... args) -> internal::MonadicResult<Result> {
      mgis::Context ctx;
      auto r = f(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a member function
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper(Result (Class::*f)(mgis::Context&, Args...)) {
    return [f](Class& self, Args... args) -> internal::MonadicResult<Result> {
      mgis::Context ctx;
      auto r = (self.*f)(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overloads above for a const member function
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper(Result (Class::*f)(mgis::Context&, Args...)
                                      const) {
    return [f](const Class& self,
               Args... args) -> internal::MonadicResult<Result> {
      mgis::Context ctx;
      auto r = (self.*f)(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a `std::function`
  template <typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper(
      std::function<Result(mgis::Context&, Args...)> f) {
    return [f](Args... args) -> internal::MonadicResult<Result> {
      mgis::Context ctx;
      auto r = f(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a `std::function` member
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper(
      std::function<Result(Class&, mgis::Context&, Args...)> f) {
    return [f](Class& self, Args... args) -> internal::MonadicResult<Result> {
      mgis::Context ctx;
      auto r = f(self, ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  /*!
   * \brief wraps a function taking an execution context as first argument, the
   * context being passed explicitly from python
   *
   * Contrary to `make_wrapper`, the context is not created internally: it is
   * provided by the caller. The result is however treated in the same way: an
   * exception is raised if it is invalid, otherwise the unwrapped value is
   * returned.
   */
  template <typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper_with_context(Result (*f)(mgis::Context&,
                                                           Args...)) {
    return [f](mgis::Context& ctx,
               Args... args) -> internal::MonadicResult<Result> {
      auto r = f(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a member function
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper_with_context(
      Result (Class::*f)(mgis::Context&, Args...)) {
    return [f](Class& self, mgis::Context& ctx,
               Args... args) -> internal::MonadicResult<Result> {
      auto r = (self.*f)(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overloads above for a const member function
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper_with_context(
      Result (Class::*f)(mgis::Context&, Args...) const) {
    return [f](const Class& self, mgis::Context& ctx,
               Args... args) -> internal::MonadicResult<Result> {
      auto r = (self.*f)(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a `std::function`
  template <typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper_with_context(
      std::function<Result(mgis::Context&, Args...)> f) {
    return [f](mgis::Context& ctx,
               Args... args) -> internal::MonadicResult<Result> {
      auto r = f(ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  //! \brief same as the overload above for a `std::function` member
  template <typename Class, typename Result, typename... Args>
  [[nodiscard]] auto make_wrapper_with_context(
      std::function<Result(Class&, mgis::Context&, Args...)> f) {
    return [f](Class& self, mgis::Context& ctx,
               Args... args) -> internal::MonadicResult<Result> {
      auto r = f(self, ctx, std::forward<Args>(args)...);
      return internal::checkContext<Result>(ctx, std::move(r));
    };
  }

  namespace detail {

    /*!
     * \brief the return value policy to be used for a wrapped function
     *
     * A `mgis::OptionalReference` is unwrapped to a reference to the held
     * value. Its lifetime is tied to the first argument of the call, which is
     * the object owning the value for the member functions returning an
     * `OptionalReference`. Hence `reference_internal` is used. For any other
     * result type, the default policy is used.
     */
    template <typename Result>
    constexpr pybind11::return_value_policy wrap_return_policy() {
      if constexpr (internal::is_optional_reference_v<Result>) {
        return pybind11::return_value_policy::reference_internal;
      } else {
        return pybind11::return_value_policy::automatic;
      }
    }  // end of wrap_return_policy

    //! \brief trait identifying the `mfem_mgis::Parameters` type
    template <typename T>
    inline constexpr bool is_parameters_v =
        std::is_same_v<std::decay_t<T>, mfem_mgis::Parameters>;

    //! \return true if the last type of the pack is a `Parameters`
    template <typename CurrentType, typename... Types>
    constexpr bool isLastTypeAParameters() {
      if constexpr (sizeof...(Types) == 0) {
        return is_parameters_v<CurrentType>;
      } else {
        return isLastTypeAParameters<Types...>();
      }
    }  // end of isLastTypeAParameters

    //! \return the number of `Parameters` types in the pack
    template <typename... Types>
    constexpr unsigned int countParameters() {
      return (is_parameters_v<Types> + ... + 0u);
    }  // end of countParameters

    /*!
     * \return true if a keyword-argument overload shall be generated for a
     * function whose argument pack is \p Types, i.e. when the last argument is
     * a unique `Parameters`
     */
    template <typename... Types>
    constexpr bool shallGenerateKwargsOverload() {
      if constexpr (sizeof...(Types) > 0) {
        return isLastTypeAParameters<Types...>() &&
               (countParameters<Types...>() == 1);
      } else {
        return false;
      }
    }  // end of shallGenerateKwargsOverload

    //! \brief the type of a keyword-argument overload parameter
    template <typename T>
    using convertArgumentForKwargsOverload =
        std::conditional_t<is_parameters_v<T>, pybind11::kwargs, T>;

    /*!
     * \brief the return type of `forwardForKwargsOverload`
     *
     * A `pybind11::kwargs` argument is converted to `Parameters`; any other
     * argument is forwarded as it is, preserving its value category. An
     * explicit return type is required here: deducing it with `auto` would
     * decay references and copy the forwarded arguments, which is impossible
     * for non-copyable types such as the context or the bound object.
     */
    template <typename T>
    using forwardResultT =
        std::conditional_t<std::is_same_v<std::decay_t<T>, pybind11::kwargs>,
                           mfem_mgis::Parameters,
                           T&&>;

    //! \brief forwards an argument of a keyword-argument overload to the
    //! wrapped function
    template <typename T>
    forwardResultT<T> forwardForKwargsOverload(T&& v) {
      if constexpr (std::is_same_v<std::decay_t<T>, pybind11::kwargs>) {
        return convertKwargsToParameters(v);
      } else {
        return static_cast<T&&>(v);
      }
    }  // end of forwardForKwargsOverload

    /*!
     * \brief builds the keyword-argument overload of a wrapped function
     *
     * The returned callable replaces the trailing `Parameters` argument by
     * `pybind11::kwargs`, so that the parameters can be passed as keyword
     * arguments. The wrapped function \p f must already hide the context and
     * check its result, i.e. it must be the output of `make_wrapper` or
     * `make_wrapper_with_context`.
     */
    template <typename Result, typename... Args, typename FunctionType>
    [[nodiscard]] auto make_kwargs_overload(FunctionType f) {
      return [f](convertArgumentForKwargsOverload<Args>... args) -> Result {
        return std::invoke(f, forwardForKwargsOverload(args)...);
      };
    }  // end of make_kwargs_overload

  }  // end of namespace detail

  /*!
   * \brief binds a function taking an execution context as first argument
   *
   * If the result type of the function is monadic, two overloads are exposed:
   * one without context, the context being created internally, and one with
   * context, the context being passed explicitly from python. In both cases an
   * exception is raised if the result is invalid. Otherwise, the function is
   * bound as it is and the context must be passed explicitly from python.
   *
   * \param[in, out] m: python module
   * \param[in] n: name under which the function must be registered
   * \param[in] f: function to bind
   * \param[in] annotations: annotations passed to pybind11's `def` method
   */
  template <typename Result, typename... Args, typename... Annotations>
  void def(pybind11::module_& m,
           const char* const n,
           Result (*f)(mgis::Context&, Args...),
           Annotations&&... annotations) {
    if constexpr (internal::isMonadicResult<Result>()) {
      auto without_ctx = make_wrapper(f);
      auto with_ctx = make_wrapper_with_context(f);
      m.def(n, without_ctx, detail::wrap_return_policy<Result>(),
            std::forward<Annotations>(annotations)...);
      m.def(n, with_ctx, detail::wrap_return_policy<Result>(),
            pybind11::arg("ctx"), std::forward<Annotations>(annotations)...);
      if constexpr (detail::shallGenerateKwargsOverload<Args...>()) {
        m.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Args...>(without_ctx),
              detail::wrap_return_policy<Result>());
        m.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           mgis::Context&, Args...>(with_ctx),
              detail::wrap_return_policy<Result>());
      }
    } else {
      m.def(n, f, std::forward<Annotations>(annotations)...);
    }
  }

  //! \brief same as the overload above for a `std::function`
  template <typename Result, typename... Args, typename... Annotations>
  void def(pybind11::module_& m,
           const char* const n,
           std::function<Result(mgis::Context&, Args...)> f,
           Annotations&&... annotations) {
    if constexpr (internal::isMonadicResult<Result>()) {
      auto without_ctx = make_wrapper(f);
      auto with_ctx = make_wrapper_with_context(f);
      m.def(n, without_ctx, detail::wrap_return_policy<Result>(),
            std::forward<Annotations>(annotations)...);
      m.def(n, with_ctx, detail::wrap_return_policy<Result>(),
            pybind11::arg("ctx"), std::forward<Annotations>(annotations)...);
      if constexpr (detail::shallGenerateKwargsOverload<Args...>()) {
        m.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Args...>(without_ctx),
              detail::wrap_return_policy<Result>());
        m.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           mgis::Context&, Args...>(with_ctx),
              detail::wrap_return_policy<Result>());
      }
    } else {
      m.def(n, std::move(f), std::forward<Annotations>(annotations)...);
    }
  }

  /*!
   * \brief binds a member function taking an execution context as second
   * argument
   *
   * See the documentation of the free function overload above.
   * \param[in, out] c: python class
   * \param[in] n: name under which the method must be registered
   * \param[in] f: method to bind
   * \param[in] annotations: annotations passed to pybind11's `def` method
   */
  template <typename Class,
            typename Result,
            typename... Args,
            typename... Annotations,
            typename... Parents>
  void def(pybind11::class_<Class, Parents...>& c,
           const char* const n,
           Result (Class::*f)(mgis::Context&, Args...),
           Annotations&&... annotations) {
    if constexpr (internal::isMonadicResult<Result>()) {
      auto without_ctx = make_wrapper(f);
      auto with_ctx = make_wrapper_with_context(f);
      c.def(n, without_ctx, detail::wrap_return_policy<Result>(),
            std::forward<Annotations>(annotations)...);
      c.def(n, with_ctx, detail::wrap_return_policy<Result>(),
            pybind11::arg("ctx"), std::forward<Annotations>(annotations)...);
      if constexpr (detail::shallGenerateKwargsOverload<Args...>()) {
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, Args...>(without_ctx),
              detail::wrap_return_policy<Result>());
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, mgis::Context&, Args...>(
                  with_ctx),
              detail::wrap_return_policy<Result>());
      }
    } else {
      c.def(n, f, std::forward<Annotations>(annotations)...);
    }
  }

  //! \brief same as the overload above for a const member function
  template <typename Class,
            typename Result,
            typename... Args,
            typename... Annotations,
            typename... Parents>
  void def(pybind11::class_<Class, Parents...>& c,
           const char* const n,
           Result (Class::*f)(mgis::Context&, Args...) const,
           Annotations&&... annotations) {
    if constexpr (internal::isMonadicResult<Result>()) {
      auto without_ctx = make_wrapper(f);
      auto with_ctx = make_wrapper_with_context(f);
      c.def(n, without_ctx, detail::wrap_return_policy<Result>(),
            std::forward<Annotations>(annotations)...);
      c.def(n, with_ctx, detail::wrap_return_policy<Result>(),
            pybind11::arg("ctx"), std::forward<Annotations>(annotations)...);
      if constexpr (detail::shallGenerateKwargsOverload<Args...>()) {
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, Args...>(without_ctx),
              detail::wrap_return_policy<Result>());
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, mgis::Context&, Args...>(
                  with_ctx),
              detail::wrap_return_policy<Result>());
      }
    } else {
      c.def(n, f, std::forward<Annotations>(annotations)...);
    }
  }

  //! \brief same as the overloads above for a `std::function` member
  template <typename Class,
            typename Result,
            typename... Args,
            typename... Annotations,
            typename... Parents>
  void def(pybind11::class_<Class, Parents...>& c,
           const char* const n,
           std::function<Result(Class&, mgis::Context&, Args...)> f,
           Annotations&&... annotations) {
    if constexpr (internal::isMonadicResult<Result>()) {
      auto without_ctx = make_wrapper(f);
      auto with_ctx = make_wrapper_with_context(f);
      c.def(n, without_ctx, detail::wrap_return_policy<Result>(),
            std::forward<Annotations>(annotations)...);
      c.def(n, with_ctx, detail::wrap_return_policy<Result>(),
            pybind11::arg("ctx"), std::forward<Annotations>(annotations)...);
      if constexpr (detail::shallGenerateKwargsOverload<Args...>()) {
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, Args...>(without_ctx),
              detail::wrap_return_policy<Result>());
        c.def(n,
              detail::make_kwargs_overload<internal::MonadicResult<Result>,
                                           Class&, mgis::Context&, Args...>(
                  with_ctx),
              detail::wrap_return_policy<Result>());
      }
    } else {
      c.def(n, std::move(f), std::forward<Annotations>(annotations)...);
    }
  }

}  // end of namespace mfem_mgis::python

#endif /* LIB_MFEM_MGIS_PYTHON_BINDINGS_HXX */