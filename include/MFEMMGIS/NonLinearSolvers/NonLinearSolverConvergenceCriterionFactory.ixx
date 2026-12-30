/*!
 * \file
 * MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.ixx
 * \brief  This file implements the methods of the
 * `StandardNonLinearSolverConvergenceCriterionGenerator` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_IXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_IXX

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  template <std::derived_from<AbstractNonLinearSolverConvergenceCriterion>
                CriterionType>
  std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
  StandardNonLinearSolverConvergenceCriterionGenerator<CriterionType>::
  operator()(Context& ctx,
             NonLinearEvolutionProblemImplementation<true>& p,
             const Parameters& parameters) noexcept {
    auto ptr = make_unique<CriterionType>(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return {};
    }
    return ptr;
  }  // end of operator()

#endif /* MFEM_USE_MPI */

  template <std::derived_from<AbstractNonLinearSolverConvergenceCriterion>
                CriterionType>
  std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
  StandardNonLinearSolverConvergenceCriterionGenerator<CriterionType>::
  operator()(Context& ctx,
             NonLinearEvolutionProblemImplementation<false>& p,
             const Parameters& parameters) noexcept {
    auto ptr = make_unique<CriterionType>(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return {};
    }
    return ptr;
  }  // end of operator()

  template <std::derived_from<AbstractNonLinearSolverConvergenceCriterion>
                CriterionType>
  StandardNonLinearSolverConvergenceCriterionGenerator<CriterionType>::
      ~StandardNonLinearSolverConvergenceCriterionGenerator() noexcept =
          default;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_IXX \
        */
