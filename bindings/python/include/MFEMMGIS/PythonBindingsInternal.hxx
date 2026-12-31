/*!
 * \file   MFEMMGIS/PythonBindingsInternal.hxx
 * \brief  internal details of the python bindings machinery of the
 * MFEM/MGIS library. This file must be included by PythonBindings.hxx, which
 * declares the exception types used below.
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PYTHON_BINDINGS_INTERNAL_HXX
#define LIB_MFEM_MGIS_PYTHON_BINDINGS_INTERNAL_HXX

#include <memory>
#include <optional>
#include <type_traits>
#include <utility>

#include "MGIS/Config.hxx"
#include "MGIS/InvalidResult.hxx"
#include "MGIS/Utilities/OptionalReference.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ExitStatus.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"
#include "MFEMMGIS/NonLinearResolutionOutput.hxx"

namespace mfem_mgis::python::internal {

  //! \brief trait used to identify `std::optional` types
  template <typename T>
  inline constexpr bool is_std_optional_v = false;
  //! \brief specialization of `is_std_optional_v`
  template <typename T>
  inline constexpr bool is_std_optional_v<std::optional<T>> = true;

  //! \brief trait used to identify `mgis::OptionalReference` types
  template <typename T>
  inline constexpr bool is_optional_reference_v = false;
  //! \brief specialization of `is_optional_reference_v`
  template <typename T>
  inline constexpr bool is_optional_reference_v<mgis::OptionalReference<T>> =
      true;

  //! \brief trait used to identify `std::unique_ptr` types
  template <typename T>
  inline constexpr bool is_unique_ptr_v = false;
  //! \brief specialization of `is_unique_ptr_v`
  template <typename T>
  inline constexpr bool is_unique_ptr_v<std::unique_ptr<T>> = true;

  //! \brief trait used to identify `std::shared_ptr` types
  template <typename T>
  inline constexpr bool is_shared_ptr_v = false;
  //! \brief specialization of `is_shared_ptr_v`
  template <typename T>
  inline constexpr bool is_shared_ptr_v<std::shared_ptr<T>> = true;

  //! \brief trait used to identify `std::pair` types whose first element is an
  //! `mfem_mgis::ExitStatus`
  template <typename T>
  inline constexpr bool is_pair_with_exit_status_v = false;
  //! \brief specialization of `is_pair_with_exit_status_v`
  template <typename T>
  inline constexpr bool
      is_pair_with_exit_status_v<std::pair<mfem_mgis::ExitStatus, T>> = true;

  /*!
   * \brief trait providing the type returned to python by a wrapped function
   *
   * A function is wrapped when its result type is \em monadic, i.e. when it
   * carries the information stating whether the call succeeded or failed:
   * - `bool`, `mgis::InvalidResult`, `mfem_mgis::NonLinearResolutionOutput`
   *   and `mfem_mgis::LinearSolverHandler`: nothing is returned to python, an
   *   exception is raised if the result is invalid;
   * - `mfem_mgis::ExitStatus`: the status is returned to python, exceptions
   *   are raised for recoverable and unrecoverable errors;
   * - `std::pair<mfem_mgis::ExitStatus, T>`: the exit status is checked as
   *   for `mfem_mgis::ExitStatus` and the pair is returned to python;
   * - `std::optional<T>`, `std::unique_ptr<T>` and `std::shared_ptr<T>`: the
   *   held value is returned to python, an exception is raised if the result
   *   is invalid. The smart pointers are returned unchanged so that they can
   *   be passed back to C++ later on;
   * - `mgis::OptionalReference<T>`: a reference to the held value is returned
   *   to python, an exception is raised if the result is invalid. The lifetime
   *   of the returned reference is tied to the first argument of the call (see
   *   `detail::wrap_return_policy`).
   */
  template <typename Result>
  struct MonadicResultType {
    //! \brief type returned to python
    using type = Result;
  };

  //! \brief specialization of `MonadicResultType`
  template <>
  struct MonadicResultType<bool> {
    //! \brief type returned to python
    using type = void;
  };

  //! \brief specialization of `MonadicResultType`
  template <>
  struct MonadicResultType<mgis::InvalidResult> {
    //! \brief type returned to python
    using type = void;
  };

  //! \brief specialization of `MonadicResultType`
  template <>
  struct MonadicResultType<mfem_mgis::NonLinearResolutionOutput> {
    //! \brief type returned to python
    using type = void;
  };

  //! \brief specialization of `MonadicResultType`
  template <>
  struct MonadicResultType<mfem_mgis::LinearSolverHandler> {
    //! \brief type returned to python
    using type = void;
  };

  //! \brief specialization of `MonadicResultType`
  template <>
  struct MonadicResultType<mfem_mgis::ExitStatus> {
    //! \brief type returned to python
    using type = mfem_mgis::ExitStatus;
  };

  //! \brief specialization of `MonadicResultType`
  template <typename T>
  struct MonadicResultType<std::pair<mfem_mgis::ExitStatus, T>> {
    //! \brief type returned to python
    using type = std::pair<mfem_mgis::ExitStatus, T>;
  };

  //! \brief specialization of `MonadicResultType`
  template <typename T>
  struct MonadicResultType<std::optional<T>> {
    //! \brief type returned to python
    using type = T;
  };

  //! \brief specialization of `MonadicResultType`
  template <typename T>
  struct MonadicResultType<mgis::OptionalReference<T>> {
    //! \brief type returned to python
    using type = T&;
  };

  //! \brief specialization of `MonadicResultType`
  template <typename T>
  struct MonadicResultType<std::unique_ptr<T>> {
    //! \brief type returned to python
    using type = std::unique_ptr<T>;
  };

  //! \brief specialization of `MonadicResultType`
  template <typename T>
  struct MonadicResultType<std::shared_ptr<T>> {
    //! \brief type returned to python
    using type = std::shared_ptr<T>;
  };

  //! \brief trait stating if the result type of a function is monadic
  template <typename Result>
  struct IsMonadicResult : std::false_type {};

  //! \brief specialization of `IsMonadicResult`
  template <>
  struct IsMonadicResult<bool> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <>
  struct IsMonadicResult<mgis::InvalidResult> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <>
  struct IsMonadicResult<mfem_mgis::NonLinearResolutionOutput>
      : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <>
  struct IsMonadicResult<mfem_mgis::LinearSolverHandler> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <>
  struct IsMonadicResult<mfem_mgis::ExitStatus> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <typename T>
  struct IsMonadicResult<std::pair<mfem_mgis::ExitStatus, T>> : std::true_type {
  };

  //! \brief specialization of `IsMonadicResult`
  template <typename T>
  struct IsMonadicResult<std::optional<T>> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <typename T>
  struct IsMonadicResult<mgis::OptionalReference<T>> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <typename T>
  struct IsMonadicResult<std::unique_ptr<T>> : std::true_type {};

  //! \brief specialization of `IsMonadicResult`
  template <typename T>
  struct IsMonadicResult<std::shared_ptr<T>> : std::true_type {};

  //! \brief a simple alias
  template <typename Result>
  using MonadicResult = typename MonadicResultType<Result>::type;

  //! \return true if the result type of a function is monadic, false otherwise
  template <typename Result>
  [[nodiscard]] constexpr bool isMonadicResult() {
    return IsMonadicResult<Result>::value;
  }

  /*!
   * \brief raises an exception carrying the error messages registered in the
   * given context
   *
   * The raised exception is a `std::runtime_error`, which pybind11 translates
   * into a python `RuntimeError`.
   * \param[in, out] ctx: execution context
   */
  [[noreturn]] void raiseFromContext(mgis::Context& ctx);

  /*!
   * \brief raises the exception associated with the given exit status
   *
   * If the status requires stopping, a `RecoverableError` or an
   * `UnrecoverableError` exception is raised, carrying the error messages
   * registered in the context. Otherwise, nothing is raised.
   * \param[in, out] ctx: execution context
   * \param[in] s: exit status to check
   */
  inline void raiseIfStopping(mgis::Context& ctx,
                              const mfem_mgis::ExitStatus s) {
    if (s.shallStop()) {
      if (s == mfem_mgis::ExitStatus::recoverableError) {
        mfem_mgis::raise<RecoverableError>(ctx.getErrorMessage());
      } else {
        mfem_mgis::raise<UnrecoverableError>(ctx.getErrorMessage());
      }
    }
  }  // end of raiseIfStopping

  /*!
   * \brief checks the result of a call and returns the value that must be
   * returned to python
   *
   * If the call failed, an exception is raised. The error message is the one
   * registered in the context. For `mfem_mgis::ExitStatus` and
   * `std::pair<mfem_mgis::ExitStatus, T>`, recoverable and unrecoverable
   * errors raise `RecoverableError` and `UnrecoverableError` exceptions.
   * \param[in, out] ctx: execution context
   * \param[in] r: result of the call
   * \return the value that must be returned to python
   */
  template <typename Result>
  [[nodiscard]] MonadicResult<Result> checkContext(mgis::Context& ctx,
                                                   Result r) {
    if constexpr (std::is_same_v<Result, bool> ||
                  std::is_same_v<Result, mgis::InvalidResult>) {
      if (mgis::isInvalid(r)) {
        raiseFromContext(ctx);
      }
    } else if constexpr (std::is_same_v<Result,
                                        mfem_mgis::NonLinearResolutionOutput> ||
                         std::is_same_v<Result,
                                        mfem_mgis::LinearSolverHandler>) {
      if (mfem_mgis::isInvalid(r)) {
        raiseFromContext(ctx);
      }
    } else if constexpr (std::is_same_v<Result, mfem_mgis::ExitStatus>) {
      raiseIfStopping(ctx, r);
      return r;
    } else if constexpr (is_pair_with_exit_status_v<Result>) {
      raiseIfStopping(ctx, r.first);
      return r;
    } else if constexpr (is_std_optional_v<Result>) {
      if (mgis::isInvalid(r)) {
        raiseFromContext(ctx);
      }
      return std::move(*r);
    } else if constexpr (is_optional_reference_v<Result>) {
      if (mgis::isInvalid(r)) {
        raiseFromContext(ctx);
      }
      return *r;
    } else if constexpr (is_unique_ptr_v<Result> || is_shared_ptr_v<Result>) {
      if (mgis::isInvalid(r)) {
        raiseFromContext(ctx);
      }
      return r;
    }
  }  // end of checkContext

}  // end of namespace mfem_mgis::python::internal

#endif /* LIB_MFEM_MGIS_PYTHON_BINDINGS_INTERNAL_HXX */