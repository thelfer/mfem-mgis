/*!
 * \file   include/MFEMMGIS/Constraints/ContactConstraintBase.hxx
 * \brief  This file declares the `ContactConstraintBase` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONTACTCONSTRAINTBASE_HXX

#include <cstddef>
#include <string>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/linalg/operator.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/InteriorPointFriction.hxx"

namespace mfem {
  // forward declaration: the linear solver is passed by reference
  class Solver;
}  // namespace mfem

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
    [[nodiscard]] virtual const std::string& getFrictionMethod() const noexcept;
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
     * \brief returns true when the contact involves the interior point
     * resolution of the Coulomb friction law
     * \return false by default; the contact constraints involving the
     * interior point resolution override it, see
     * RigidBodyUnilateralContact
     * \see InteriorPointFriction
     */
    [[nodiscard]] virtual bool hasInteriorPointFriction() const noexcept;
    /*!
     * \brief the contact-friction problem of the constraint is resolved by
     * the reduced second-order cone complementarity problem (scope 2 of
     * the interior point resolution)
     * \return false by default; the contact constraints involving the
     * full interior point resolution override it, see
     * RigidBodyUnilateralContact
     * \note the contact membership and the friction state are then resolved
     * by the path following of the reduced SOCCP: no row of the constraint
     * is exposed to the enforcement, and the contact action enters the
     * residual as the resolved loads
     * \see InteriorPointContactResolution, hasInteriorPointFriction
     */
    [[nodiscard]] virtual bool hasInteriorPointContactResolution()
        const noexcept;
    /*!
     * \brief the cone dimension of the interior point contact resolution of
     * the constraint: mesh_dimension for a contact with friction, one in the
     * frictionless limit (zero friction coefficient), where the single cone
     * of each candidate node is the normal complementarity (issue #627)
     * \return zero by default; the contact constraints involving the interior
     * point contact resolution override it
     * \see InteriorPointContactResolution, hasInteriorPointContactResolution
     */
    [[nodiscard]] virtual int getInteriorPointContactConeDimension()
        const noexcept;
    /*!
     * \brief collect the candidate nodes of the contact into the merged
     * interior point contact problem (issue #627)
     *
     * The contact-friction SOCCP is a product of Lorentz cones, one family
     * per candidate node: the candidate nodes of all the contact constraints
     * resolved by the interior point method are concatenated in one problem,
     * coupled only through the structural tangent. The candidate nodes of
     * this constraint are appended to the merged arrays, in the order of the
     * candidate rows, and a record carrying the offset of the constraint in
     * the merged arrays, the candidate row of each of its nodes and the rows
     * whose normal displacement is imposed is appended to the records
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] primary_dofs: primary degrees of freedom of the problem
     * \param[in, out] candidates: the merged candidate nodes and records
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * the interior point contact resolution override it, see
     * RigidBodyUnilateralContact::collectInteriorPointContactCandidates
     * \see InteriorPointContactResolution::solve
     */
    [[nodiscard]] virtual bool collectInteriorPointContactCandidates(
        Context& ctx,
        const mfem::Vector& u,
        const std::vector<int>& primary_dofs,
        InteriorPointContactCandidates& candidates) noexcept;
    /*!
     * \brief scatter the resolved forces of the merged interior point contact
     * problem back to the candidate layout of the constraint (issue #627)
     *
     * The forces of the record of this constraint in the merged result are
     * scattered to the candidate rows, the gaps and the slips in balance
     * with them are updated, and the largest normal force and the largest
     * product of a contact force and of the associated gap and slip are
     * recorded for `areInteriorPointContactLawsSatisfied`
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] result: the merged resolution result
     * \param[in] candidates: the merged candidate nodes collected by
     * `collectInteriorPointContactCandidates`
     * \param[in] record: the record of this constraint
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * the interior point contact resolution override it, see
     * RigidBodyUnilateralContact::applyInteriorPointContactResult
     * \see InteriorPointContactResolution::solve
     */
    [[nodiscard]] virtual bool applyInteriorPointContactResult(
        Context& ctx,
        const mfem::Vector& u,
        const InteriorPointContactResolution::Result& result,
        const InteriorPointContactCandidates& candidates,
        const InteriorPointContactCandidates::Record& record) noexcept;
    /*!
     * \brief check that the contact laws are satisfied at the given estimate
     * of the solution by the forces resolved by the interior point contact
     * resolution, see `applyInteriorPointContactResult`
     * \param[in] u: estimate of the solution, at which the residual has been
     * evaluated
     * \param[in] largest_displacement: largest displacement of the structure on
     * all the processes
     * \return true if the contact laws are satisfied on this process
     * \note the convergence criteria of the solver only monitor the balance of
     * the forces, which holds whatever the contact laws when no contact force
     * has been resolved yet, or when the gap depends on the displacement in a
     * non linear way
     */
    [[nodiscard]] virtual bool areInteriorPointContactLawsSatisfied(
        const mfem::Vector& u, const real largest_displacement) const noexcept;
    /*!
     * \brief check if a constraint enforced by elimination acts on a node which
     * may come into contact
     * \param[in] rows: rows of the other constraint
     * \return true if one of the columns of the rows is a degree of freedom of
     * a candidate node of this process
     */
    [[nodiscard]] virtual bool actOnContactCandidates(
        const mfem::SparseMatrix& rows) const noexcept;
    /*!
     * \brief collect the interior point friction unknowns of the constraint
     * \param[out] active_rows: the candidate row of each friction unknown
     * block, in the extension order: the blocks are laid out as
     * `n_t` entries per candidate row
     * \param[out] n_t: the tangential dimension, `mesh_dimension - 1`
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * the interior point resolution override it. The enforcement calls this
     * method when it builds the constraint data: the friction unknowns
     * follow the multiplier rows of the coupled system, and their number
     * and layout are fixed by the call
     */
    virtual bool collectInteriorPointFrictionState(
        std::vector<int>& active_rows, std::size_t& n_t) const noexcept;
    /*!
     * \brief build the interior point friction system of the constraint
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[out] rows: the slip rows `d sigma / d u` of the friction
     * unknowns: `n_t` rows per active candidate row, in the full space,
     * lifted to the primary space by the caller
     * \param[out] loads: the dependence of the structural residual on the
     * friction forces: `n_t` columns per active candidate row, in the full
     * space, lifted to the primary space by the caller
     * \param[out] hessian: the barrier Hessian `mu_b H(T)` of the friction
     * unknowns, block diagonal, `n_t x n_t` blocks
     * \param[out] rhs: the barrier equations `sigma(u) + mu_b g(T)` of the
     * interior point resolution, flat, one block of `n_t` entries per
     * candidate row: the blocks of the nodes which carry no friction vanish
     * \return true on success
     * \note the default does nothing; only the contact constraints involving
     * the interior point resolution override it, see
     * RigidBodyUnilateralContact and InteriorPointFriction
     */
    [[nodiscard]] virtual bool buildInteriorPointFrictionSystem(
        Context& ctx,
        const mfem::Vector& u,
        mfem::SparseMatrix& rows,
        mfem::SparseMatrix& loads,
        mfem::SparseMatrix& hessian,
        mfem::Vector& rhs) const noexcept;
    /*!
     * \brief apply the friction force corrections of the coupled system
     * \param[in] active_rows: the candidate row of each friction unknown
     * block, as collected by `collectInteriorPointFrictionState`
     * \param[in] n_t: the tangential dimension
     * \param[in] corrections: the corrections of the coupled solution,
     * `n_t` entries per active candidate row, in the same order
     * \note the default does nothing; only the contact constraints involving
     * the interior point resolution override it: the friction forces are
     * the state of the resolution, corrected along with the multipliers
     */
    virtual void addInteriorPointFrictionCorrections(
        const std::vector<int>& active_rows,
        const std::size_t n_t,
        const real* corrections) const noexcept;
    /*!
     * \brief the interior point resolution component of the constraint
     * \return nullptr by default; the component of the contact constraints
     * involving the interior point resolution, which carries the barrier
     * parameter, the schedule state and the cone radii, see
     * InteriorPointFriction
     */
    [[nodiscard]] virtual InteriorPointFriction* interiorPointFriction()
        const noexcept;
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
