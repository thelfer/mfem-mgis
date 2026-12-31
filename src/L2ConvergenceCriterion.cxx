/*!
 * \file   src/L2ConvergenceCriterion.cxx
 * \brief  This file implements the `L2ConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/NonLinearSolvers/L2ConvergenceCriterion.hxx"

namespace mfem_mgis {

  /*!
   * \brief extract the tolerances from the given parameters
   * \param[in] throwing: dummy attribute to state that this function may
   * throw
   * \param[in] params: parameters
   * \return the relative and absolute tolerances
   * \throws std::runtime_error if a parameter is invalid
   */
  [[nodiscard]] static auto extractTolerances(attributes::Throwing,
                                              const Parameters& params) {
    struct Tolerances {
      //! \brief relative tolerance
      real relative_tolerance;
      //! \brief absolute tolerance
      real absolute_tolerance;
    };
    using Problem = AbstractNonLinearEvolutionProblem;
    auto validator =
        ParametersValidator{}
            .add<real>(Problem::SolverRelativeTolerance,
                       "relative tolerance on the L2 norm of the residual")
            .add<real>(Problem::SolverAbsoluteTolerance,
                       "absolute tolerance on the L2 norm of the residual");
    validator.validate(may_throw, params);
    return Tolerances{
        .relative_tolerance = get_if<real>(
            may_throw, params, Problem::SolverRelativeTolerance, real{}),
        .absolute_tolerance = get_if<real>(
            may_throw, params, Problem::SolverAbsoluteTolerance, real{})};
  }  // end of extractTolerances

#ifdef MFEM_USE_MPI

  L2ConvergenceCriterion::L2ConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& params)
      : comm(p.getFiniteElementSpace().GetComm()) {
    const auto tolerances = extractTolerances(may_throw, params);
    this->relative_tolerance = tolerances.relative_tolerance;
    this->absolute_tolerance = tolerances.absolute_tolerance;
  }  // end of L2ConvergenceCriterion

#endif /* MFEM_USE_MPI */

  L2ConvergenceCriterion::L2ConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<false>&,
      const Parameters& params) {
    const auto tolerances = extractTolerances(may_throw, params);
    this->relative_tolerance = tolerances.relative_tolerance;
    this->absolute_tolerance = tolerances.absolute_tolerance;
  }  // end of L2ConvergenceCriterion

  bool L2ConvergenceCriterion::setGlobalResidualReferenceNorm(
      Context& ctx, const real v) noexcept {
    if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    this->global_residual_reference_norm = v;
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void L2ConvergenceCriterion::unsetGlobalResidualReferenceNorm() noexcept {
    this->global_residual_reference_norm.reset();
  }  // end of unsetGlobalResidualReferenceNorm

  std::optional<real> L2ConvergenceCriterion::getGlobalResidualReferenceNorm()
      const noexcept {
    return this->global_residual_reference_norm;
  }  // end of getGlobalResidualReferenceNorm

  bool L2ConvergenceCriterion::setRelativeTolerance(
      Context&, const real v) noexcept {
    this->relative_tolerance = v;
    return true;
  }  // end of setRelativeTolerance

  bool L2ConvergenceCriterion::setAbsoluteTolerance(
      Context&, const real v) noexcept {
    this->absolute_tolerance = v;
    return true;
  }  // end of setAbsoluteTolerance

  bool L2ConvergenceCriterion::isSatisfied(
      Context&, const CheckArguments& s) const noexcept {
#ifdef MFEM_USE_MPI
    const auto sq_norm = this->comm != MPI_COMM_NULL
                             ? mfem::InnerProduct(this->comm, s.r, s.r)
                             : mfem::InnerProduct(s.r, s.r);
#else  /* MFEM_USE_MPI */
    const auto sq_norm = mfem::InnerProduct(s.r, s.r);
#endif /* MFEM_USE_MPI */
    const auto norm = std::sqrt(sq_norm);
    //
    if (!isValid(this->global_residual_reference_norm)) {
      this->global_residual_reference_norm = norm;
    }
    //
    return norm <= std::max(this->relative_tolerance *
                                (*(this->global_residual_reference_norm)),
                            this->absolute_tolerance);
  }  // end of isSatisfied

  L2ConvergenceCriterion::~L2ConvergenceCriterion() = default;

}  // end of namespace mfem_mgis
