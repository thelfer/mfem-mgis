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
     * \brief initialize the active set at the beginning of a time step, if it
     * is empty, with the nodes of the deformed structure which touch the body
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     * \note this method is called before the prediction, on all the processes.
     * The default does nothing, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool initializeActiveSet(
        Context& ctx, const mfem::Vector& u0) noexcept;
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
     * \param[in] stiffnesses: diagonal of the jacobian of the problem
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant
     * \param[in] slip_tolerance: the slips smaller than this value are not
     * significant
     * \param[out] changed: set to true if the exposed constraint data must be
     * rebuilt, i.e. if the friction state modifies the exposed rows
     * \param[out] variation: square of the norm of the variation of the
     * friction forces due to the update of their directions, before any
     * acceleration. It is local to the process in parallel computations
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact. The tolerances
     * are guidance: an implementation may decide the significance of the
     * forces and of the slips with its own criteria
     */
    [[nodiscard]] virtual bool updateFrictionState(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& forces,
        const mfem::Vector& stiffnesses,
        const real force_tolerance,
        const real slip_tolerance,
        bool& changed,
        real& variation) noexcept;
    /*!
     * \brief returns true if the contact is enforced by the force-as-load
     * splitting route of issue #594, instead of by exposed rows
     * \return false by default; the frictionless contact constraints override
     * it when the splitting enforcement is selected, see
     * RigidBodyUnilateralContact
     * \note the splitting route carries the normal contact force as a dual
     * variable refreshed by a projected and accelerated update, the force
     * entering the primal solve as an explicit load: no row of the constraint
     * is exposed to the solver. It is the force-as-load sibling of the
     * friction loop, see `addFrictionContribution` and `updateFrictionState`
     */
    [[nodiscard]] virtual bool isSplittingEnforced() const noexcept;
    /*!
     * \brief disable the force-as-load splitting route for the current
     * resolution, falling back to the exact route
     * \note the default does nothing; the contact constraints enforcing the
     * splitting route override it: they expose their rows again, so that the
     * constraint is enforced by the active-set method with the true tangent.
     * It is called by the constrained nonlinear solver when the splitting
     * iteration stalls, see `ConstrainedNewtonSolver` and issue #594. The
     * disabling lasts for the current resolution only: it is lifted at the
     * beginning of the next time step, see `updateConstraintValue`
     */
    virtual void disableSplittingEnforcement();
    /*!
     * \brief initialize the normal contact force dual variable of a contact
     * constraint enforced by the splitting route at the beginning of a
     * resolution
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     * \note the default does nothing; only the contact constraints enforced by
     * the splitting route override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool initializeSplittingState(
        Context& ctx, const mfem::Vector& u0) noexcept;
    /*!
     * \brief add the normal contact forces of a contact constraint enforced by
     * the splitting route to the residual
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[out] residual: residual, to which the contact forces are added
     * \return true on success
     * \note the default does nothing; only the contact constraints enforced by
     * the splitting route override it, see RigidBodyUnilateralContact. The
     * contact tangent is not added: the frozen stiffness of the splitting
     * route carries no penalty term, the fixed point being exact and the rate
     * not, see issue #594
     */
    [[nodiscard]] virtual bool addSplittingContribution(
        Context& ctx, const mfem::Vector& u,
        mfem::Vector& residual) noexcept;
    /*!
     * \brief update the normal contact force dual variable of a contact
     * constraint enforced by the splitting route from the solution of the last
     * primal solve
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last primal solve
     * \param[in] stiffnesses: diagonal of the jacobian of the problem, which
     * sets the augmentation parameter of the dual update
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant
     * \param[out] moved: set to true if the contact forces moved, so that the
     * splitting iteration must iterate again
     * \return true on success
     * \note the default does nothing; only the contact constraints enforced by
     * the splitting route override it, see RigidBodyUnilateralContact. The
     * update is the projected dual update `lambda <- Pi(lambda + rho g(u))` of
     * the splitting route, accelerated by the Crossed-Secant algorithm before
     * the projection, see issue #594
     */
    [[nodiscard]] virtual bool updateSplittingState(
        Context& ctx, const mfem::Vector& u, const mfem::Vector& stiffnesses,
        const real force_tolerance, bool& moved) noexcept;
    /*!
     * \brief accumulate the coupling of the friction loads to the normal
     * contact multipliers into a sparse matrix
     * \param[in, out] coupling: the matrix is accumulated as `mu tau` for
     * the slipping nodes which carry a friction load, tau the LIVE slip
     * direction h/|h| at the current estimate of the unknowns: one entry per
     * degree of freedom of the node, in the row of the exposed normal row of
     * the node, and without the row scale factor: the caller multiplies the
     * entries by the scale of the row, see
     * ConstraintEnforcement::assembleCoupledSystem
     * \param[in] row_multipliers: the physical normal forces conjugate to
     * the exposed rows, in the exposed-row order
     * \param[in] u: current estimate of the solution
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact. This coupling is
     * J_uc^f of the variant 5 linearization of R5.03.52: the friction load
     * mu P tau depends on the normal multiplier P, and the coupled Newton
     * iteration on the system with the multipliers as unknowns is consistent
     * only if this dependence is linearized; without it the inner iteration
     * converges only linearly at the friction front
     */
    virtual void accumulateFrictionCoupling(
        mfem::SparseMatrix& coupling,
        const mfem::Vector& row_multipliers,
        const mfem::Vector& u) const noexcept;
    /*!
     * \brief notify the contact constraint of the degrees of freedom handled
     * by the Dirichlet boundary conditions
     * \param[in] dofs: the essential degrees of freedom of the problem
     * \note the default does nothing; the contact constraints involving
     * friction override it: the multiplier rows of the coupled system shall
     * not act on the essential degrees of freedom, which the enforcement
     * rejects, so that the constraint withholds the rows wholly determined
     * by the boundary conditions, see RigidBodyUnilateralContact. The
     * enforcement notifies the contact constraints at the beginning of its
     * build, which is the single entry point of all the build paths
     */
    virtual void notifyEssentialContactDofs(
        const std::vector<size_type>& dofs) noexcept;
    /*!
     * \brief set the time increment of the current time step
     * \param[in] dt: time increment
     * \note this method is called at the beginning of each time step, before
     * `updateConstraintValue`. The displacement of the rigid body during the
     * time step, to which the slip is relative, depends on it
     */
    void setTimeIncrement(const real dt) noexcept;
    //! \brief destructor
    ~ContactConstraintBase() override;

   protected:
    //! \brief time increment of the current time step
    real time_increment = real{};
  };  // end of struct ContactConstraintBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX */
