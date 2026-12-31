/*!
 * \file   PythonBindings.cxx
 * \brief  this file implements the python bindings machinery of the
 * MFEM/MGIS library
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/PythonBindings.hxx"

namespace mfem_mgis::python {

  RecoverableError::~RecoverableError() noexcept = default;

  UnrecoverableError::~UnrecoverableError() noexcept = default;

  namespace internal {

    void raiseFromContext(mgis::Context& ctx) {
      mfem_mgis::raise<>(ctx.getErrorMessage());
    }  // end of raiseFromContext

    // Compile-time verification of the mapping between the monadic result
    // types of the MFEM/MGIS library and the types returned to python.
    static_assert(isMonadicResult<bool>());
    static_assert(isMonadicResult<mgis::InvalidResult>());
    static_assert(isMonadicResult<mfem_mgis::NonLinearResolutionOutput>());
    static_assert(isMonadicResult<mfem_mgis::LinearSolverHandler>());
    static_assert(isMonadicResult<mfem_mgis::ExitStatus>());
    static_assert(isMonadicResult<std::pair<mfem_mgis::ExitStatus, int>>());
    static_assert(isMonadicResult<std::optional<int>>());
    static_assert(isMonadicResult<mgis::OptionalReference<int>>());
    static_assert(isMonadicResult<std::unique_ptr<int>>());
    static_assert(isMonadicResult<std::shared_ptr<int>>());
    static_assert(!isMonadicResult<int>());
    static_assert(!isMonadicResult<void>());

    static_assert(std::is_void_v<MonadicResult<bool>>);
    static_assert(std::is_void_v<MonadicResult<mgis::InvalidResult>>);
    static_assert(
        std::is_void_v<MonadicResult<mfem_mgis::NonLinearResolutionOutput>>);
    static_assert(
        std::is_void_v<MonadicResult<mfem_mgis::LinearSolverHandler>>);
    static_assert(std::is_same_v<MonadicResult<mfem_mgis::ExitStatus>,
                                 mfem_mgis::ExitStatus>);
    static_assert(
        std::is_same_v<MonadicResult<std::pair<mfem_mgis::ExitStatus, int>>,
                       std::pair<mfem_mgis::ExitStatus, int>>);
    static_assert(std::is_same_v<MonadicResult<std::optional<int>>, int>);
    static_assert(
        std::is_same_v<MonadicResult<mgis::OptionalReference<int>>, int&>);
    static_assert(std::is_same_v<MonadicResult<std::unique_ptr<int>>,
                                 std::unique_ptr<int>>);
    static_assert(std::is_same_v<MonadicResult<std::shared_ptr<int>>,
                                 std::shared_ptr<int>>);

    // The explicit instantiations below force the compilation of every branch
    // of `checkContext`, so that errors in branches unused by the functions
    // bound so far are caught early.
    template void checkContext<bool>(mgis::Context&, bool);
    template void checkContext<mgis::InvalidResult>(mgis::Context&,
                                                    mgis::InvalidResult);
    template void checkContext<mfem_mgis::NonLinearResolutionOutput>(
        mgis::Context&, mfem_mgis::NonLinearResolutionOutput);
    template void checkContext<mfem_mgis::LinearSolverHandler>(
        mgis::Context&, mfem_mgis::LinearSolverHandler);
    template mfem_mgis::ExitStatus checkContext<mfem_mgis::ExitStatus>(
        mgis::Context&, mfem_mgis::ExitStatus);
    template std::pair<mfem_mgis::ExitStatus, int>
    checkContext<std::pair<mfem_mgis::ExitStatus, int>>(
        mgis::Context&, std::pair<mfem_mgis::ExitStatus, int>);
    template int checkContext<std::optional<int>>(mgis::Context&,
                                                  std::optional<int>);
    template int& checkContext<mgis::OptionalReference<int>>(
        mgis::Context&, mgis::OptionalReference<int>);
    template std::unique_ptr<int> checkContext<std::unique_ptr<int>>(
        mgis::Context&, std::unique_ptr<int>);
    template std::shared_ptr<int> checkContext<std::shared_ptr<int>>(
        mgis::Context&, std::shared_ptr<int>);

  }  // end of namespace internal

}  // end of namespace mfem_mgis::python