/*!
 * \file   include/MFEMMGIS/Constraints/FrictionAccumulation.hxx
 * \brief  This file declares the shared friction accumulation helpers, used
 * by the constrained Newton solver and by the prediction of the unknowns at
 * the beginning of a time step
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_FRICTIONACCUMULATION_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_FRICTIONACCUMULATION_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct AbstractConstraint;
  struct ConstraintEnforcement;

  /*!
   * \brief recover the Lagrange multipliers associated with the rows of all
   * the constraints from an estimate of the solution and of the residual
   * \param[in] constraints: multi-point constraints, in the order in which
   * they were added to the problem
   * \param[in] enforcement: the constraint enforcement mechanism, which
   * provides the blocks and the eliminators of the constraints enforced by
   * elimination and the multipliers of the constraints enforced by Lagrange
   * multipliers
   * \param[in] residual: residual associated with the estimate of the
   * solution
   * \param[out] lambda: multipliers conjugate to the exposed rows of all
   * the constraints, ordered as the constraint rows
   * \note this is the shared implementation of the multiplier recovery used
   * by the constrained Newton solver and by the prediction of the unknowns
   * at the beginning of a time step. For the constraints enforced by
   * elimination, the multipliers are recovered from the components of the
   * residual associated with the slaved degrees of freedom of each block,
   * `lambda_k = -B_s^{-T} r_s`. This recovery is exact at the solution of
   * the constrained problem, where the residual belongs to the range of
   * `C^T`, and is an estimate of the multipliers at any other estimate of
   * the solution. The multipliers of the constraints enforced by Lagrange
   * multipliers are the multipliers stored in the enforcement, divided by
   * the row norms
   * \see ConstrainedNewtonSolver, ConstraintEnforcement
   */
  MFEM_MGIS_EXPORT void backComputeMultipliers(
      const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
      const ConstraintEnforcement& enforcement,
      const mfem::Vector& residual,
      mfem::Vector& lambda) noexcept;

  /*!
   * \brief add the friction contributions of the contact constraints
   * involving friction to the residual and to the jacobian
   * \param[in, out] ctx: execution context
   * \param[in] constraints: multi-point constraints, in the order in which
   * they were added to the problem
   * \param[in] u: current estimate of the solution
   * \param[out] residual: residual, to which the friction force is added
   * \param[out] jacobian: jacobian, to which the consistent friction
   * tangent is added. The matrix is not finalized: see
   * `finalizeFrictionTangent`
   * \param[in] enforcement: the constraint enforcement mechanism, which
   * provides the multipliers of the constraints enforced by Lagrange
   * multipliers, which set the friction bound
   * \param[in] elimination_multiplier_estimate: estimate of the Lagrange
   * multipliers of the constraints enforced by elimination, ordered as in
   * `backComputeMultipliers`, which sets the friction bound of these
   * constraints; a null pointer stands for an unavailable estimate, and the
   * friction bound of the constraints enforced by elimination is then zero
   * \return true on success
   * \note this is the shared implementation of the friction accumulation
   * used by the constrained Newton solver and by the prediction of the
   * unknowns at the beginning of a time step. The normal contact
   * multipliers, which set the friction bound, are the normal forces
   * supported by the contacted nodes. For the contact constraints enforced
   * by Lagrange multipliers, they are the multipliers of the coupled
   * system, stored in `ConstraintEnforcement::multipliers`. For the contact
   * constraints enforced by elimination, they are read from the estimate
   * passed by the caller and refreshed by it from the residual of the
   * current iterate, so that the bound is self-consistent with the load it
   * generates. A contact constraint enforced by elimination for which no
   * estimate is available yet sees a zero friction bound. The friction law
   * is added by the constraint itself, see
   * `ContactConstraintBase::addFrictionContribution`. A failure is
   * registered in the execution context
   * \see backComputeMultipliers, finalizeFrictionTangent
   */
  MFEM_MGIS_EXPORT bool addFrictionContributions(
      Context& ctx,
      const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
      const mfem::Vector& u,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian,
      const ConstraintEnforcement& enforcement,
      const mfem::Vector* elimination_multiplier_estimate) noexcept;

  /*!
   * \brief finalize the friction tangent collected by
   * `addFrictionContributions` and strip the essential degrees of freedom
   * from it in parallel computations
   * \param[in, out] jacobian: friction tangent, not finalized
   * \param[in] essential_dofs: degrees of freedom handled by the Dirichlet
   * boundary conditions
   * \param[in] parallel: boolean stating if the computations are parallel
   * \note the friction tangent has been added without finalizing it, see
   * `addFrictionContributions`. In parallel computations, the rows and the
   * columns of the essential degrees of freedom are eliminated from the
   * jacobian of the problem, hence from the friction tangent, as the
   * friction residual is zeroed at the essential degrees of freedom. In
   * sequential computations there is nothing to strip: the essential
   * degrees of freedom are not primary degrees of freedom
   * \see addFrictionContributions
   */
  MFEM_MGIS_EXPORT void finalizeFrictionTangent(
      mfem::SparseMatrix& jacobian,
      const std::vector<size_type>& essential_dofs,
      const bool parallel) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_FRICTIONACCUMULATION_HXX */