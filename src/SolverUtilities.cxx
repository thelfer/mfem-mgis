/*!
 * \file   src/SolverUtilities.cxx
 * \brief  This file implements the functions declared in
 * `MFEMMGIS/Utilities/SolverUtilities.hxx`
 * \author Thomas Helfer
 * \date   30/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include "mfem/linalg/solvers.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/linalg/hypre.hpp"
#endif /* MFEM_USE_MPI */
#ifdef MFEM_USE_PETSC
#include "mfem/linalg/petsc.hpp"
#endif /* MFEM_USE_PETSC */
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/RebuildingLinearSolver.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief return the linear solver underlying a rebuilding wrapper, or the
     * given linear solver if it is not wrapped
     * \param[in] ls: linear solver
     * \note the Krylov solvers of hypre are wrapped in a
     * `RebuildingLinearSolver`, see issue #610; the functions inspecting them
     * shall look through the wrapper
     */
    [[nodiscard]] const LinearSolver&
    seeThroughRebuildingLinearSolver(const LinearSolver& ls) noexcept {
#ifdef MFEM_USE_MPI
      if (const auto* w = dynamic_cast<const RebuildingLinearSolver*>(&ls)) {
        return w->getUnderlyingLinearSolver();
      }
#endif /* MFEM_USE_MPI */
      return ls;
    }  // end of seeThroughRebuildingLinearSolver

  }  // namespace

  std::vector<std::string> getIterativeSolverParametersList() {
    using Problem = AbstractNonLinearEvolutionProblem;
    return {Problem::SolverVerbosityLevel, Problem::SolverRelativeTolerance,
            Problem::SolverAbsoluteTolerance,
            Problem::SolverMaximumNumberOfIterations};
  }  // end of getIterativeSolverParametersList

  template <typename SolverType>
  static void setSolverParametersImplementation(attributes::Throwing,
                                                SolverType& s,
                                                const Parameters& params) {
    using Problem = AbstractNonLinearEvolutionProblem;
    checkParameters(throwing, params, getIterativeSolverParametersList());
    if (contains(params, Problem::SolverVerbosityLevel)) {
      s.SetPrintLevel(
          get<int>(throwing, params, Problem::SolverVerbosityLevel));
    }
    if (contains(params, Problem::SolverRelativeTolerance)) {
      s.SetRelTol(
          get<double>(throwing, params, Problem::SolverRelativeTolerance));
    }
    if (contains(params, Problem::SolverAbsoluteTolerance)) {
      s.SetAbsTol(
          get<double>(throwing, params, Problem::SolverAbsoluteTolerance));
    }
    if (contains(params, Problem::SolverMaximumNumberOfIterations)) {
      s.SetMaxIter(
          get<int>(throwing, params, Problem::SolverMaximumNumberOfIterations));
    }
  }  // end of setSolverParametersImplementation

  bool setSolverParameters(Context& ctx,
                           IterativeSolver& s,
                           const Parameters& params) noexcept {
    try {
      setSolverParametersImplementation(throwing, s, params);
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
    return true;
  }  // end of setSolverParameters

#ifdef MFEM_USE_PETSC
  bool setSolverParameters(Context& ctx,
                           mfem::PetscNonlinearSolver& s,
                           const Parameters& params) noexcept {
    try {
      setSolverParametersImplementation(throwing, s, params);
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
    return true;
  }    // end of setSolverParameters
#endif /* MFEM_USE_PETSC */

  void setSolverParameters(attributes::Throwing,
                           IterativeSolver& s,
                           const Parameters& params) {
    setSolverParametersImplementation(throwing, s, params);
  }  // end of setSolverParameters

#ifdef MFEM_USE_PETSC
  void setSolverParameters(attributes::Throwing,
                           mfem::PetscNonlinearSolver& s,
                           const Parameters& params) {
    setSolverParametersImplementation(throwing, s, params);
  }    // end of setSolverParameters
#endif /* MFEM_USE_PETSC */

  template <typename SolverType>
  inline constexpr auto hasGetMaxIter = requires(const SolverType& l) {
    { l.GetMaxIter() } -> std::same_as<int>;
  };

  void clearHypreErrors() noexcept {
#ifdef MFEM_USE_MPI
    HYPRE_ClearAllErrors();
#endif /* MFEM_USE_MPI */
  }    // end of clearHypreErrors

  bool hasConverged(const LinearSolver& ls) noexcept {
    const auto& effective = seeThroughRebuildingLinearSolver(ls);
    if (const auto* isolver = dynamic_cast<const IterativeSolver*>(&effective);
        isolver != nullptr) {
      return isolver->GetConverged();
    }
#ifdef MFEM_USE_MPI
    auto check_hypre_solver_convergence =
        []<typename SolverType>(const SolverType* ptr) {
          if constexpr (hasGetMaxIter<SolverType>) {
            int niter;
            ptr->GetNumIterations(niter);
            return niter < ptr->GetMaxIter();
          } else {
            return true;
          }
        };
    if (const auto* hptr = dynamic_cast<const mfem::HyprePCG*>(&effective);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreGMRES*>(&effective);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreFGMRES*>(&effective);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of hasConverged

  std::optional<int> getNumberOfIterationsAtConvergence(
      const LinearSolver& ls) noexcept {
    const auto& effective = seeThroughRebuildingLinearSolver(ls);
    if (const auto* isolver = dynamic_cast<const IterativeSolver*>(&effective);
        isolver != nullptr) {
      return isolver->GetNumIterations();
    }
#ifdef MFEM_USE_MPI
    auto get_hypre_solver_iterations =
        []<typename SolverType>(const SolverType* ptr) {
          int niter;
          ptr->GetNumIterations(niter);
          return niter;
        };
    if (const auto* hptr = dynamic_cast<const mfem::HyprePCG*>(&effective);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreGMRES*>(&effective);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreFGMRES*>(&effective);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
#endif /* MFEM_USE_MPI */
    // reached if the solver is not an iterative solver
    return {};
  }  // end of getNumberOfIterationsAtConvergence
}  // end of namespace mfem_mgis
