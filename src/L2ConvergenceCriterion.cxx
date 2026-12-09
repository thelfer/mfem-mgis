/*!
 * \file   src/L2ConvergenceCriterion.cxx
 * \brief  This file implements the `L2ConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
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

  namespace {

    using Problem = AbstractNonLinearEvolutionProblem;

    //! \brief the tolerances of a convergence criterion
    struct Tolerances {
      //! \brief relative tolerance
      real rel_tol;
      //! \brief absolute tolerance
      real abs_tol;
    };

    /*!
     * \brief extract the tolerances from the given parameters
     * \param[in] params: parameters
     * \return the tolerances
     * \throws std::runtime_error if a parameter is invalid
     */
    auto extractTolerances(const Parameters& params) {
      auto validator =
          ParametersValidator{}
              .add<real>(Problem::SolverRelativeTolerance,
                         "relative tolerance on the L2 norm of the residual")
              .add<real>(Problem::SolverAbsoluteTolerance,
                         "absolute tolerance on the L2 norm of the residual");
      validator.validate(may_throw, params);
      return Tolerances{
          .rel_tol = get_if<real>(may_throw, params,
                                  Problem::SolverRelativeTolerance, real{}),
          .abs_tol = get_if<real>(may_throw, params,
                                  Problem::SolverAbsoluteTolerance, real{})};
    }

  }  // end of anonymous namespace

#ifdef MFEM_USE_MPI

  L2ConvergenceCriterion::L2ConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& params)
      : comm(p.getFiniteElementSpace().GetComm()) {
    const auto tolerances = extractTolerances(params);
    this->rel_tol = tolerances.rel_tol;
    this->abs_tol = tolerances.abs_tol;
  }  // end of L2ConvergenceCriterion

#endif /* MFEM_USE_MPI */

  L2ConvergenceCriterion::L2ConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<false>&,
      const Parameters& params) {
    const auto tolerances = extractTolerances(params);
    this->rel_tol = tolerances.rel_tol;
    this->abs_tol = tolerances.abs_tol;
  }  // end of L2ConvergenceCriterion

  bool L2ConvergenceCriterion::setReferenceResidualNorm(Context& ctx,
                                                        const real v) noexcept {
    if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    this->reference_residual_norm = v;
    return true;
  }  // end of setReferenceResidualNorm

  void L2ConvergenceCriterion::unsetReferenceResidualNorm() noexcept {
    this->reference_residual_norm.reset();
  }  // end of unsetReferenceResidualNorm

  std::optional<real> L2ConvergenceCriterion::getReferenceResidualNorm()
      const noexcept {
    return this->reference_residual_norm;
  }  // end of getReferenceResidualNorm

  bool L2ConvergenceCriterion::isSatisfied(
      Context&, const mfem::Vector& r) const noexcept {
#ifdef MFEM_USE_MPI
    const auto sq_norm = this->comm != MPI_COMM_NULL
                             ? mfem::InnerProduct(this->comm, r, r)
                             : mfem::InnerProduct(r, r);
#else  /* MFEM_USE_MPI */
    const auto sq_norm = mfem::InnerProduct(r, r);
#endif /* MFEM_USE_MPI */
    const auto norm = std::sqrt(sq_norm);
    //
    if (!this->reference_residual_norm.has_value()) {
      this->reference_residual_norm = norm;
    }
    //
    return norm <= std::max(this->rel_tol * (*(this->reference_residual_norm)),
                            this->abs_tol);
  }  // end of isSatisfied

  L2ConvergenceCriterion::~L2ConvergenceCriterion() = default;

}  // end of namespace mfem_mgis
