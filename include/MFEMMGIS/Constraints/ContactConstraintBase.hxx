/*!
 * \file   include/MFEMMGIS/Constraints/ContactConstraintBase.hxx
 * \brief  This file declares the `ContactConstraintBase` class
 * \author Thomas Helfer
 * \date   26/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX

#include <string>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Context;

  /*!
   * \brief base class for contact constraints
   *
   * This class gathers the features specific to the physical modelling of
   * contact, i.e. friction, which are not handled by `ConstraintBase`. A
   * contact constraint may be frictionless, in which case the default
   * implementations below apply, or it may involve friction, in which case
   * `hasFriction` returns true and the friction contribution is added to the
   * residual and to the jacobian by `addFrictionContribution`, the friction
   * state being initialized and updated by the constrained nonlinear solver,
   * see `RigidBodyUnilateralContact` and
   * `ConstrainedNewtonSolver::initializeFrictionStates`.
   *
   * \see ConstraintBase, RigidBodyUnilateralContact
   */
  struct MFEM_MGIS_EXPORT ContactConstraintBase : ConstraintBase {
    /*!
     * \brief returns true if the contact involves friction
     * \return false by default; the contact constraints involving friction
     * override it, see RigidBodyUnilateralContact::hasFriction
     */
    [[nodiscard]] virtual bool hasFriction() const noexcept;
    /*!
     * \brief get the name of the friction resolution method of the contact
     * \return the empty string by default; the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact::getFrictionMethod
     */
    [[nodiscard]] virtual const std::string& getFrictionMethod()
        const noexcept;
    /*!
     * \brief add the friction contribution of a contact constraint involving
     * friction to the residual and to the jacobian
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] normal_multipliers: the normal contact multipliers associated
     * with the exposed rows of the constraint, which set the friction bound,
     * in physical units, i.e. the normal forces supported by the contacted
     * nodes
     * \param[out] residual: residual, to which the friction force is added
     * \param[out] jacobian: jacobian, to which the consistent friction
     * tangent is added
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool addFrictionContribution(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& normal_multipliers,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) noexcept;
    /*!
     * \brief initialize the friction state at the beginning of a resolution:
     * the slip is measured from the state at the beginning of the time step
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step. The slip is
     * the tangential displacement since this state
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool initializeFrictionState(
        Context& ctx, const mfem::Vector& u0) noexcept;
    /*!
     * \brief update the friction state of a contact constraint involving
     * friction from the solution and the multipliers of the last internal
     * solve
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last internal solve
     * \param[in] forces: normal forces supported by the contacted nodes,
     * associated with the exposed rows of the constraint
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant
     * \param[in] slip_tolerance: the slips smaller than this value are not
     * significant
     * \param[out] changed: set to true if the exposed constraint data must be
     * rebuilt, i.e. if the friction state modifies the exposed rows
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool updateFrictionState(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& forces,
        const real force_tolerance,
        const real slip_tolerance,
        bool& changed) noexcept;
    //! \brief destructor
    ~ContactConstraintBase() override;
  };  // end of struct ContactConstraintBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX */
