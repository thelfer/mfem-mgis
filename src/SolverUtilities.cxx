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
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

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
    auto validator =
        ParametersValidator{}.add(getIterativeSolverParametersList());
    validator.validate(throwing, params);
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
    if (const auto* isolver = dynamic_cast<const IterativeSolver*>(&ls);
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
    if (const auto* hptr = dynamic_cast<const mfem::HyprePCG*>(&ls);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreGMRES*>(&ls);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreFGMRES*>(&ls);
        hptr != nullptr) {
      return check_hypre_solver_convergence(hptr);
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of hasConverged

  std::optional<int> getNumberOfIterationsAtConvergence(
      const LinearSolver& ls) noexcept {
    if (const auto* isolver = dynamic_cast<const IterativeSolver*>(&ls);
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
    if (const auto* hptr = dynamic_cast<const mfem::HyprePCG*>(&ls);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreGMRES*>(&ls);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
    if (const auto* hptr = dynamic_cast<const mfem::HypreFGMRES*>(&ls);
        hptr != nullptr) {
      return get_hypre_solver_iterations(hptr);
    }
#endif /* MFEM_USE_MPI */
    // reached if the solver is not an iterative solver
    return {};
  }  // end of getNumberOfIterationsAtConvergence
}  // end of namespace mfem_mgis
