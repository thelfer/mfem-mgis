/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointFriction.hxx
 * \brief  This file declares the `InteriorPointFriction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTFRICTION_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTFRICTION_HXX

#include <vector>
#include <cstddef>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief interior point resolution of the Coulomb friction law
   *
   * This class carries the barrier law and the schedule of the
   * friction-only interior point resolution of the Coulomb friction law
   * (issue #599, specification `ipm-soccp-spec.md`, section 9): the
   * friction forces of the contacted nodes are resolved monolithically by
   * the log-barrier homotopy of the ball section of the Coulomb cone, the
   * cone radius of a node being `c_i = mu P_i`, `P_i` the normal contact
   * force read from the multipliers of the exposed normal rows.
   *
   * At the Newton level, with the contact statuses frozen and the normal
   * rows exact, the resolution is the primal-dual barrier system
   *
   * E1: `A du + sum_i T_i = r0` (the equilibrium, `A` the structural
   * tangent condensed by the normal rows, `r0` the residual without the
   * friction loads),
   *
   * E2_i: `sigma_i + mu_b g(T_i) = 0`, `g(T) = 2 T / (c^2 - |T|^2)`,
   *
   * the barrier equation of the ball `D(c_i)`: `sigma_i` the slip of the
   * node at the corrected displacement (the tangential displacement since
   * the beginning of the time step, in the tangent basis), `T_i` the
   * friction force (physical units, in the tangent basis, opposite to the
   * slip in the sliding states), `mu_b > 0` the barrier parameter. The
   * iterates `T_i` are kept strictly inside the balls, the schedule
   * `mu_b <- kappa mu_b` driving the path to its limit `mu_b -> 0+`: the
   * sticking states are `sigma -> 0` with `T` at the equilibrium value,
   * the sliding states `|T| -> c` with `sigma` opposite to `T`. The
   * disjunctive Coulomb law is recovered in the limit, without any
   * combinatorial decision on the stick/slip statuses and without any
   * augmentation parameter.
   *
   * The class is the law, the schedule and the state of the resolution:
   * the assembly of the coupled system (E1, E2), the Newton iterations and
   * the linear solves belong to the enforcement machinery which drives it
   * (the specification, section 9.3). The nodes whose cone radius is not
   * positive carry no friction: their barrier equations and their Hessian
   * blocks vanish.
   *
   * \see RigidBodyUnilateralContact, ContactConstraintBase
   */
  struct MFEM_MGIS_EXPORT InteriorPointFriction {
    /*!
     * \brief the schedule parameters of the barrier homotopy
     *
     * The defaults are the values validated by the scope 1 prototype
     * (`study-ipm-scope1-prototype.py`, 10/10 tests): the initial barrier
     * is anchored on the scales of the problem, the schedule is geometric,
     * and the path limit and the ball margin are consistent: at the
     * sliding states the barrier solution sits at `c - |T| ~ mu_b/|sigma|`,
     * so the margin must be finer than the floor, else the Newton
     * iteration stalls at the boundary of the balls.
     */
    struct Parameters {
      /// \brief the initial barrier: `mu_b^0 = theta` times the largest of
      /// two anchors: the complementarity product `|sigma| c` (the Mehrotra
      /// gap at the start), and the conditioning anchor
      /// `barrier_stiffness c^2 / (2 k)`, `k` being the stiffness of the
      /// nodes: the barrier Hessian at the center of the balls is then
      /// `theta barrier_stiffness / k`, which is large with respect to the
      /// compliance of the structure in any system of units. A weakly
      /// conditioned start makes the first Newton step overshoot the balls (the
      /// linearization is nearly tangent to the root), pin the forces at
      /// the machine-precision margin, and turn the Newton iteration into
      /// a crawling sequence
      real theta = 1.0;
      /// \brief the barrier stiffness at the start of the schedule: the
      /// barrier Hessian at the center of the balls is
      /// `theta barrier_stiffness / k`
      real barrier_stiffness = 1e3;
      /// \brief the schedule: `mu_b <- kappa mu_b`
      real kappa = 0.2;
      /// \brief the path limit: `mu_min = floor max(c)^2 / k`. The barrier
      /// parameter is an energy: `c / k` is the displacement of a node under
      /// the largest friction force
      real floor = 1e-10;
      /// \brief the fraction-to-the-boundary margin on the balls
      real margin = 1e-13;
      /// \brief the tolerance on the barrier equations of the Newton iteration
      real tolerance = 1e-13;
    };  // end of struct Parameters

    /*!
     * \brief default constructor
     */
    InteriorPointFriction() = default;
    /*!
     * \brief configure the resolution
     * \param[in, out] ctx: execution context
     * \param[in] n_t: the tangential dimension, `mesh_dimension - 1`
     * \return true on success
     * \note the state is reset: the cone radii are empty, the barrier
     * parameter is zero
     */
    [[nodiscard]] bool configure(Context& ctx, const std::size_t n_t);
    /*!
     * \brief configure the resolution
     * \param[in, out] ctx: execution context
     * \param[in] n_t: the tangential dimension, `mesh_dimension - 1`
     * \param[in] p: the schedule parameters
     * \return true on success
     * \note the state is reset: the cone radii are empty, the barrier
     * parameter is zero
     */
    [[nodiscard]] bool configure(Context& ctx,
                                 const std::size_t n_t,
                                 const Parameters& p);
    /*!
     * \brief set the cone radii of the nodes
     * \param[in, out] ctx: execution context
     * \param[in] radii: one radius per node, `c_i = mu P_i`: the nodes
     * whose radius is not positive carry no friction
     * \return true on success
     * \note the law holds no friction-force state (the forces belong to the
     * caller and are passed to the barrier evaluation as a parameter): this
     * only refreshes the radii and the active count. The caller
     * re-interiorizes its own state against the new balls
     * (`interiorizeForces`) when the membership changes, as the accelerated
     * or the lagged states of the augmented Lagrangian route may lie
     * outside the refreshed ball
     */
    bool setConeRadii(Context& ctx, const mfem::Vector& radii);
    /*!
     * \brief start a resolution: reset the barrier parameter
     * \param[in, out] ctx: execution context
     * \param[in] slip_scale: the scale of the slips at the current
     * estimate, `max_i |sigma_i|`
     * \param[in] largest_stiffness: the largest stiffness of the nodes in
     * contact, which converts the friction forces to displacements
     * \return true on success
     */
    bool startResolution(Context& ctx,
                         const real slip_scale,
                         const real largest_stiffness = real{1});
    /*!
     * \brief advance the barrier schedule: `mu_b <- kappa mu_b`
     * \param[in, out] ctx: execution context
     * \return false when the schedule has reached the path limit, true
     * otherwise
     */
    bool advanceSchedule(Context& ctx);
    /*!
     * \brief re-interiorize a friction force vector against the current
     * cone radii
     * \param[in, out] T: the friction forces, flat, one block of `n_t`
     * entries per node: each block is scaled inside the ball of its cone
     * radius, and the blocks of the nodes which carry no friction vanish
     * \note the law holds no friction-force state, so this is how the
     * callers which hold the state themselves re-interiorize it: the
     * refreshed cone radii of the active-set iterations may shrink below
     * the carried-over forces, which must be scaled back inside the balls
     * before the barrier law is evaluated
     */
    void interiorizeForces(mfem::Vector& T) const noexcept;
    /*!
     * \brief the barrier equation residual `sigma + mu_b g(T)`
     * \param[in, out] ctx: execution context
     * \param[in] T: the friction forces, flat, `n_nodes * n_t` entries
     * \param[in] sigma: the slips, same layout as `T`
     * \param[out] out: the residual, same layout as `T`: the blocks of the
     * nodes which carry no friction vanish
     * \return true on success
     */
    [[nodiscard]] bool barrierResidual(Context& ctx,
                                       const mfem::Vector& T,
                                       const mfem::Vector& sigma,
                                       mfem::Vector& out) const noexcept;
    /*!
     * \brief error on the friction forces due to the barrier equations
     * \param[in] T: the friction forces, flat, `n_nodes * n_t` entries
     * \param[in] sigma: the slips, same layout as `T`
     * \return the largest correction of the friction forces required by the
     * barrier equations, divided by the largest cone radius
     * \note the correction of a node is the solution of
     * `(mu_b H(T) + I / k) dT = -(sigma + mu_b g(T))`, `k` being the stiffness
     * given to `startResolution`
     */
    [[nodiscard]] real barrierError(const mfem::Vector& T,
                                    const mfem::Vector& sigma) const noexcept;
    /*!
     * \brief the barrier Hessian `mu_b H(T)`, block diagonal
     * \param[in, out] ctx: execution context
     * \param[in] T: the friction forces, flat, `n_nodes * n_t` entries
     * \param[out] out: accumulated on the current content of the matrix:
     * the `n_t x n_t` block of each node is added at its offset, the
     * blocks of the nodes which carry no friction vanishing
     * \return true on success
     * \note `H(T) = 2 [(c^2 - |T|^2) I + 2 T T^T] / (c^2 - |T|^2)^2` is
     * symmetric positive definite at `|T| < c`: the coupled system of the
     * resolution is the saddle-point structure of the Lagrange
     * multipliers route, the friction forces playing the role of the
     * multiplier unknowns
     */
    [[nodiscard]] bool barrierHessian(Context& ctx,
                                      const mfem::Vector& T,
                                      mfem::SparseMatrix& out) const;
    /*!
     * \brief the matrix of the primal-dual linearization of the barrier
     * equations, block diagonal
     *
     * With the multiplier `z_i` of the ball of a node as an additional unknown,
     * the barrier equations are `sigma_i + z_i T_i = 0` and
     * `z_i (c_i^2 - |T_i|^2) = 2 mu_b`. The elimination of the correction of
     * `z_i` leaves the residual given by `barrierResidual` and the matrix
     * `z_i (I + 2 T_i T_i^T / (c_i^2 - |T_i|^2))`. It is equal to
     * `barrierHessian` when the second equation is satisfied. The Newton
     * iterations based on `barrierHessian` only converge in a neighbourhood of
     * the solution whose size is proportional to the barrier parameter
     * \param[in, out] ctx: execution context
     * \param[in] T: the friction forces, flat, `n_nodes * n_t` entries
     * \param[out] out: accumulated on the current content of the matrix
     * \return true on success
     */
    [[nodiscard]] bool primalDualHessian(Context& ctx,
                                         const mfem::Vector& T,
                                         mfem::SparseMatrix& out) const;
    /*!
     * \brief apply the corrections of the primal-dual linearization
     * \param[in, out] T: the friction forces, flat, `n_nodes * n_t` entries,
     * the ones given to `primalDualHessian`
     * \param[in] dT: the corrections of the friction forces, same layout
     * \note each node has its own step lengths, which keep its friction force
     * inside its ball and its multiplier positive
     */
    void applyPrimalDualCorrection(mfem::Vector& T,
                                   const mfem::Vector& dT) const noexcept;
    /*!
     * \brief the fraction-to-the-boundary step length on the balls
     * \param[in] T: the friction forces, flat, `n_nodes * n_t` entries
     * \param[in] dT: the correction on the friction forces, same layout
     * \return the greatest `alpha` in `[0, 1]` such that
     * `|T_i + alpha dT_i| <= (1 - margin) c_i` for every node carrying
     * friction
     */
    [[nodiscard]] real ballStepBound(const mfem::Vector& T,
                                     const mfem::Vector& dT) const noexcept;
    /*!
     * \brief the barrier parameter of the schedule
     */
    [[nodiscard]] real barrierParameter() const noexcept { return this->mu_b; }
    /*!
     * \brief true when the schedule has reached the path limit
     */
    [[nodiscard]] bool scheduleDone() const noexcept;
    /*!
     * \brief the tolerance on the barrier equations of the Newton iteration
     */
    [[nodiscard]] real tolerance() const noexcept { return this->p.tolerance; }
    /*!
     * \brief the tangential dimension
     */
    [[nodiscard]] std::size_t tangentialDimension() const noexcept {
      return this->n_t;
    }
    /*!
     * \brief the node count carrying friction
     */
    [[nodiscard]] std::size_t activeNodeCount() const noexcept {
      return this->n_active;
    }
    /*!
     * \brief the cone radii
     */
    [[nodiscard]] const mfem::Vector& coneRadii() const noexcept {
      return this->radii;
    }
    /*!
     * \brief set the barrier parameter (the restoration of a saved state)
     * \param[in, out] ctx: execution context
     * \param[in] mu_b: the barrier parameter, non-negative: zero restores
     * the not-started state, when no node carries friction
     * \return true on success
     */
    bool setBarrierParameter(Context& ctx, const real mu_b);
    /*!
     * \brief the schedule parameters
     */
    [[nodiscard]] const Parameters& parameters() const noexcept {
      return this->p;
    }
    /*!
     * \brief destructor
     */
    ~InteriorPointFriction() = default;

   private:
    /*!
     * \brief the path limit, `floor max(c)^2 / k`
     */
    [[nodiscard]] real floorValue() const noexcept;
    /*!
     * \brief re-interiorize a friction force block against the ball
     */
    void interiorize(mfem::Vector& block, const real c) const noexcept;

    /// \brief the tangential dimension
    std::size_t n_t = 0;
    /// \brief the schedule parameters
    Parameters p{};
    /// \brief the cone radii, one per node
    mfem::Vector radii{};
    /// \brief the node count carrying friction
    std::size_t n_active = 0;
    /// \brief the multipliers of the balls, one per node, null if they are
    /// not initialized
    mutable std::vector<real> multipliers{};
    /// \brief the largest stiffness of the nodes in contact
    real stiffness = 1.0;
    /// \brief the barrier parameter
    real mu_b = 0.0;
  };  // end of struct InteriorPointFriction

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTFRICTION_HXX */