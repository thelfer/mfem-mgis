/*!
 * \file   include/MFEMMGIS/ContactConstraintBase.hxx
 * \brief  This file declares the `ContactConstraintBase` class
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONTACTCONSTRAINTBASE_HXX
#define LIB_MFEM_MGIS_CONTACTCONSTRAINTBASE_HXX

#include <string>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ConstraintBase.hxx"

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
   * residual and to the jacobian by `addFrictionContribution`, see
   * `RigidBodyUnilateralContact`.
   *
   * \see ConstraintBase, RigidBodyUnilateralContact
   */
  struct MFEM_MGIS_EXPORT ContactConstraintBase : ConstraintBase {
    /*!
     * \brief returns true if the contact involves friction
     * \return false by default; the contact constraints involving friction
     * override it, see RigidBodyUnilateralContact::hasFriction
     */
    [[nodiscard]] virtual bool hasFriction() const noexcept { return false; }
    /*!
     * \brief get the name of the friction resolution method of the contact
     * \return the empty string by default; the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact::getFrictionMethod
     */
    [[nodiscard]] virtual const std::string& getFrictionMethod()
        const noexcept {
      static const std::string empty_string;
      return empty_string;
    }
    /*!
     * \brief add the friction contribution of a contact constraint involving
     * friction to the residual and to the jacobian
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] u_ref: predictor state at the beginning of the time step,
     * the reference state of the slip increments; it is used by the friction
     * resolution methods evaluating a slip-dependent law during the internal
     * solves, the others ignore it
     * \param[in] normal_multipliers: the normal contact multipliers associated
     * with the exposed rows of the constraint, which set the friction bound
     * \param[out] residual: residual, to which the friction force is added
     * \param[out] jacobian: jacobian, to which the consistent friction tangent
     * is added
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool addFrictionContribution(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& u_ref,
        const mfem::Vector& normal_multipliers,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) noexcept {
      return true;
    }
    /*!
     * \brief fill the couplings between the equilibrium equations and the
     * normal multipliers of the SemiSmoothNewton resolution method
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] normal_multipliers: multipliers conjugate to the exposed
     * rows of the constraint
     * \param[out] normal_rows: exposed row index of the normal multiplier
     * coupled to each entry
     * \param[out] cols: degree of freedom coupled to each entry
     * \param[out] coeffs: coupling coefficient of each entry, which is the
     * derivative of the friction load applied to the degree of freedom with
     * respect to the normal multiplier
     * \return true on success
     * \note the default fills nothing; only the contact constraints
     * involving friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool addFrictionEquilibriumCouplings(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& normal_multipliers,
        mfem::Array<int>& normal_rows,
        mfem::Array<int>& cols,
        mfem::Array<real>& coeffs) noexcept {
      return true;
    }
    /*!
     * \brief update the friction state of a contact constraint involving
     * friction from the solution and the multipliers of the last internal
     * solve
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last internal solve
     * \param[in] u_ref: reference state of the resolution, i.e. the predictor
     * state at the beginning of the time step: the slip increment which sets
     * the friction direction is measured with respect to it
     * \param[in] multipliers: multipliers conjugate to the exposed rows of
     * the constraint, as provided by the solver
     * \param[out] changed: set to true if the friction state changed, i.e. if
     * the exposed constraint data must be rebuilt
     * \param[out] moved: set to true if the friction contributions moved, so
     * that the active-set loop of the solver must iterate again
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool updateFrictionState(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& u_ref,
        const mfem::Vector& multipliers,
        bool& changed,
        bool& moved) noexcept {
      changed = false;
      moved = false;
      return true;
    }
    /*!
     * \brief update the contact stiffness estimates of a contact constraint
     * from the diagonal of the jacobian of the problem at the current
     * estimate of the solution
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] diag: diagonal of the jacobian of the problem, indexed by
     * the global degrees of freedom. In parallel computations only the
     * entries owned by the calling process are filled; the contact rows of
     * the process only reference owned degrees of freedom, so the estimates
     * are complete on every process
     * \return true on success
     * \note the default does nothing; the contact constraints whose friction
     * resolution method requires contact stiffness estimates override it,
     * see RigidBodyUnilateralContact::updateContactStiffnessEstimates
     */
    [[nodiscard]] virtual bool updateContactStiffnessEstimates(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& diag) noexcept {
      return true;
    }
    /*!
     * \brief prepare the elastic predictor trial resolving the re-stick of
     * the slipping nodes: the tangential rows of the slipping nodes are
     * exposed, locking their tangential displacement at the reference state,
     * so that the solver can solve the increment with the trial row structure
     * and compare the tie reaction of each probed node, the friction
     * required to hold it, to the friction bound
     * \param[in, out] ctx: execution context
     * \param[in] u_ref: reference state of the resolution, i.e. the predictor
     * state at the beginning of the time step
     * \param[out] probed: set to true if at least one slipping node was tied,
     * i.e. if the trial solve must be run
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool prepareFrictionTrial(Context& ctx,
                                                    const mfem::Vector& u_ref,
                                                    bool& probed) noexcept {
      probed = false;
      return true;
    }
    /*!
     * \brief resolve the elastic predictor trial from the multipliers of the
     * trial solve: a probed node whose tie reaction falls within the friction
     * bound sticks again, the other probed nodes keep slipping
     * \param[in, out] ctx: execution context
     * \param[in] multipliers: multipliers conjugate to the exposed rows of
     * the trial solve, as provided by the solver
     * \param[out] changed: set to true if the stick/slip state changed, i.e.
     * if the exposed constraint data must be rebuilt
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool resolveFrictionTrial(
        Context& ctx, const mfem::Vector& multipliers, bool& changed) noexcept {
      changed = false;
      return true;
    }
    /*!
     * \brief abort the elastic predictor trial: the stick/slip state is
     * restored to the state it had before the trial was prepared
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool abortFrictionTrial(Context& ctx) noexcept {
      return true;
    }
    /*!
     * \brief reset the re-stick probes of the slipping nodes, so that each
     * node is probed at most once per time step
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the ratchet prevents the period-2 oscillation of a marginal node
     * which the trial sticks again and the bound test releases: once probed,
     * a node is not probed again within the time step. The default does
     * nothing; only the contact constraints involving friction override it,
     * see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool resetFrictionReStickProbes(
        Context& ctx) noexcept {
      return true;
    }
    /*!
     * \brief commit the friction state computed by the last update of the
     * friction state at the end of the time step: for the PrimalDualActiveSet
     * friction resolution method the plastic slip frozen during the internal
     * solves is replaced by the pending plastic slip, so that the next time
     * step starts from a consistent plastic state
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool commitFrictionPlasticState(
        Context& ctx) noexcept {
      return true;
    }
    /*!
     * \brief fill the exposed rows whose multiplier is prescribed and their
     * prescribed values
     * \param[in, out] ctx: execution context
     * \param[in] multipliers: multipliers conjugate to the exposed rows of
     * the constraint, from which the prescribed values are computed
     * \param[out] rows: indices of the exposed rows, ordered as the exposed
     * constraint matrix of the constraint
     * \param[out] targets: prescribed multipliers conjugate to the rows
     * \return true on success
     *
     * \note the default prescribes no row; only the contact constraints
     * involving friction override it, see RigidBodyUnilateralContact
     */
    [[nodiscard]] virtual bool getPrescribedMultipliers(
        Context& ctx,
        const mfem::Vector& multipliers,
        mfem::Array<int>& rows,
        mfem::Vector& targets) noexcept {
      return true;
    }
    /*!
     * \brief returns true if the slipping nodes prescribe the multipliers of
     * their tangential rows
     * \return false by default; true for the friction resolution methods
     * prescribing the multipliers of the slipping nodes, see
     * RigidBodyUnilateralContact::prescribesSlipMultipliers
     */
    [[nodiscard]] virtual bool prescribesSlipMultipliers() const noexcept {
      return false;
    }
    /*!
     * \brief collect the degrees of freedom on which the contact constraint
     * applies a contribution that is not carried by an exposed row
     * \param[out] dofs: degrees of freedom on which the constraint acts
     * beyond its exposed rows
     * \note the default fills nothing: a constraint exposing rows (every
     * friction resolution method other than the AugmentedLagrangian one, and
     * the frictionless contact) is covered by the check performed on its
     * exposed rows. A constraint applying a contribution without exposing any
     * row -- the AugmentedLagrangian friction resolution method, which
     * applies the contact reaction as an external load -- overrides it, see
     * RigidBodyUnilateralContact::getContactDofs
     */
    virtual void getContactDofs(mfem::Array<int>& dofs) const noexcept {}
    //! \brief destructor
    ~ContactConstraintBase() override;
  };  // end of struct ContactConstraintBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONTACTCONSTRAINTBASE_HXX */
