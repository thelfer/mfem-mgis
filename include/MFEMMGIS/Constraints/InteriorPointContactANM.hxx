/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx
 * \brief  This file declares the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation of the interior
 * point path following (issue #599, phase 3): the system is cast as
 * `R(x, tau) = A x + b + Q(x, x) - tau F = 0`, the bilinear and linear
 * parts being those of the extended coupled system of the Mehrotra driver,
 * with the non-smooth equation recast as the Hadamard product
 * `s . s - ell(wt) . ell(wt) = 0` to remove the non-differentiability of
 * the norm at zero slip
 * \author Thomas Helfer
 * \date   28/12/2026
 * \see    InteriorPointContact, ipm-soccp-spec.md
 */

#ifndef LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX
#define LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX

#include <cstddef>
#include <optional>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

namespace mfem_mgis {

  /*!
   * \brief the bilinear system of the contact-friction SOCCP for the Asymptotic
   * Numerical Method
   *
   * The state is the one of the extended coupled system of the Mehrotra
   * driver, `x = [du (m); rt (nd); wt (nd); s (n)]`, `nd = n d` the number
   * of cone entries and `d` the cone dimension. The system reads
   *
   * ```
   * R(x, tau) = A x + b + Q(x, x) - tau F = 0
   * ```
   *
   * with the rows, in the conventions of the library residual (the
   * kinematic row is the opposite of the second row of the paper):
   *
   * - equilibrium: `A_struct du - B_t^T rt + res`;
   * - kinematics: `B_t du + w_t + E s - wt`;
   * - Jordan complementarity: `wt ∘ rt` (bilinear), the barrier parameter
   *   entering as `- tau e`;
   * - non-smooth equation, Hadamard recast: `s . s - ell(wt) . ell(wt)`,
   *   equivalent to `s = ell(wt)` under the tracking of `s >= 0`.
   *
   * The linear part `A x + b` and the bilinear part `Q(x, xtilde)` are
   * exposed separately: the Taylor recurrence of the continuation solves,
   * at each order, the Jacobian system with the right-hand side built from
   * the bilinear terms of the lower orders. The Jacobian is the derivative
   * of `R` with respect to `x`: the Jordan row carries the arrow matrices
   * `Arw(wt)` and `Arw(rt)`, and the Hadamard row carries the derivative of
   * `ell(wt)^2`, which is twice the tangential part of `wt`.
   *
   * \see InteriorPointContactExtendedModel, ipm-soccp-spec.md section 10
   */
  struct InteriorPointContactANMSystem {
    /*!
     * \brief constructor
     * \param[in] A_: the free structural tangent, `m x m`
     * \param[in] B_t_: the rescaled contact rows, `nd x m`
     * \param[in] res_: the structural residual without the contact loads,
     * `m` entries, solver convention (`f_int - f_ext`)
     * \param[in] w_t_: the gap-driven kinematic term, `nd` entries
     * \param[in] n_: the number of contact nodes
     * \param[in] d_: the cone dimension
     */
    InteriorPointContactANMSystem(const mfem::SparseMatrix& A_,
                                  const mfem::SparseMatrix& B_t_,
                                  const mfem::Vector& res_,
                                  const mfem::Vector& w_t_,
                                  const int n_,
                                  const int d_)
        : A(A_), B_t(B_t_), res(res_), w_t(w_t_), n(n_), d(d_) {}
    //! \brief the free structural tangent
    const mfem::SparseMatrix& A;
    //! \brief the rescaled contact rows
    const mfem::SparseMatrix& B_t;
    //! \brief the structural residual without the contact loads
    const mfem::Vector& res;
    //! \brief the gap-driven kinematic term
    const mfem::Vector& w_t;
    //! \brief the number of contact nodes
    const int n;
    //! \brief the cone dimension
    const int d;
    /*!
     * \brief the number of entries of the state vector: `m + 2 n d + n`
     * \return the state size
     */
    [[nodiscard]] std::size_t stateSize() const noexcept {
      return A.Width() + 2 * static_cast<std::size_t>(n) * d + n;
    }
    /*!
     * \brief the linear part of the system: `A x + b`
     * \param[in] x: the state vector
     * \param[out] out: the linear part, of the state layout
     *
     * The equilibrium and kinematic rows are linear in the state; the
     * Jordan and Hadamard rows are bilinear and vanish here. The constant
     * term `b` carries the structural residual and the gap-driven term.
     */
    void linearPart(const mfem::Vector& x, mfem::Vector& out) const;
    /*!
     * \brief the bilinear part of the system: `Q(x, xtilde)`
     * \param[in] x: the first state vector
     * \param[in] xtilde: the second state vector
     * \param[out] out: the bilinear part, of the state layout
     *
     * The Jordan row reads `wt ∘ rttilde` and the Hadamard row
     * `s . stilde - ell(wt) . ell(wttilde)`: the non-smooth equation is
     * cast as a difference of Hadamard products so that the series
     * expansion of the continuation is smooth at zero slip.
     */
    void bilinearPart(const mfem::Vector& x,
                      const mfem::Vector& xtilde,
                      mfem::Vector& out) const;
    /*!
     * \brief the barrier vector `F`: the unit of the Jordan algebra in the
     * Jordan row of each node, zero elsewhere
     * \param[out] out: the barrier vector, of the state layout
     */
    void barrierVector(mfem::Vector& out) const;
    /*!
     * \brief the residual of the system: `R(x, tau) = A x + b + Q(x, x) - tau
     * F`
     * \param[in] x: the state vector
     * \param[in] tau: the barrier parameter
     * \param[out] out: the residual, of the state layout
     */
    void residual(const mfem::Vector& x,
                  const real tau,
                  mfem::Vector& out) const;
    /*!
     * \brief the action of the Jacobian of the system with respect to the
     * state at `x`: `J(x) delta`
     * \param[in] x: the state vector at which the Jacobian is computed
     * \param[in] delta: the direction
     * \param[out] out: the action of the Jacobian, of the state layout
     *
     * The Jordan row carries the arrow matrices `Arw(wt)` acting on
     * `delta_rt` and `Arw(rt)` acting on `delta_wt`; the Hadamard row
     * carries the derivative of `ell(wt)^2`, which is twice the tangential
     * part of `wt`, and `2 diag(s)` acting on `delta_s`.
     */
    void jacobianApply(const mfem::Vector& x,
                       const mfem::Vector& delta,
                       mfem::Vector& out) const;
    /*!
     * \brief assemble the jacobian of the system with respect to the state
     * at `x` as an explicit sparse matrix
     * \param[in] x: the state vector at which the jacobian is computed
     * \param[out] out: the jacobian, a square matrix of the state layout
     *
     * The blocks are those of `jacobianApply`: the equilibrium and the
     * kinematic rows are constant, the Jordan rows carry the arrow matrices
     * `Arw(wt)` and `Arw(rt)` of the state at `x` and the Hadamard rows
     * carry twice the tangential part of `wt` and `2 diag(s)`. The matrix
     * is exposed for the Taylor recurrence of the continuation, which
     * solves the linear systems of all the orders with a single
     * factorization of this matrix, see `InteriorPointContactANMStep`
     */
    void jacobianMatrix(const mfem::Vector& x, mfem::SparseMatrix& out) const;
  };  // end of struct InteriorPointContactANMSystem

  /*!
   * \brief a step of the Asymptotic Numerical Method continuation of the
   * contact-friction SOCCP path (issue #599, phase 3)
   *
   * Given an expansion point `(x0, tau0)` — a converged Mehrotra iterate —
   * the step computes the Taylor coefficients of the path
   * `a -> (x(a), tau(a)) = (x0, tau0) + sum_{k >= 1} a^k (x_k, tau_k)`
   * solution of the shifted system `R(x, tau) - tau R(x0, tau0) / tau0 = 0`
   * (eq. (48) of the paper), which vanishes at the expansion point even
   * though the Mehrotra iterate does not solve the system exactly,
   * following Algorithm 2 of the paper: the jacobian at the expansion point
   * is factorized once and the orders are solved in turn, the first-order
   * term fixing the scaling by the arc-length constraint
   * `tau_1^2 + ||x_1||^2 = kappa^2`, the higher orders carrying the
   * bilinear terms of the lower orders and the same constraint
   * `x_k^T x_1 + tau_k tau_1 = 0`. The radius of convergence is estimated
   * by `amax = (tol ||x_1|| / ||x_N||)^(1/(N-1))` (eq. (56)) and the
   * scaling parameter is rescaled when the last coefficient degenerates
   * (Algorithm 2, lines 10-13)
   * \see InteriorPointContactANMSystem, ipm-soccp-spec.md
   */
  struct InteriorPointContactANMStep {
    /*!
     * \brief constructor
     * \param[in] sys_: the bilinear system of the continuation
     * \param[in] N_: the expansion order: the coefficients of orders 1 to
     * `N` are computed, `N` being at least 2 for the radius of convergence
     * to be defined
     * \param[in] tol_: the tolerance of the radius of convergence estimate
     */
    InteriorPointContactANMStep(const InteriorPointContactANMSystem& sys_,
                                const size_type N_,
                                const real tol_)
        : sys(sys_), N(N_), tol(tol_) {}
    //! \brief the result of a step of the continuation
    struct Result {
      //! \brief the Taylor coefficients `x_k`, of the state layout, k = 1..N
      std::vector<mfem::Vector> x;
      //! \brief the Taylor coefficients `tau_k`, k = 1..N
      std::vector<real> tau;
      //! \brief the radius of convergence of the series, eq. (56)
      real amax;
      //! \brief the scaling parameter, rescaled when the last coefficient
      //! degenerates (Algorithm 2, lines 10-13)
      real kappa;
    };
    /*!
     * \brief compute the Taylor coefficients of the path at the expansion
     * point `(x0, tau0)`
     * \param[in] ctx: execution context
     * \param[in] x0: the state at the expansion point
     * \param[in] tau0: the barrier parameter at the expansion point: it
     * must be strictly positive, as the shifted system divides by it
     * \param[in] kappa: the scaling parameter of the arc-length constraint
     * \return the coefficients of orders 1 to `N`, the radius of
     * convergence and the updated scaling parameter, or an empty optional
     * if the inputs are inconsistent or the jacobian at the expansion point
     * is singular
     */
    [[nodiscard]] std::optional<Result> compute(Context& ctx,
                                                const mfem::Vector& x0,
                                                const real tau0,
                                                const real kappa) const;
    //! \brief the bilinear system of the continuation
    const InteriorPointContactANMSystem& sys;
    //! \brief the expansion order
    const size_type N;
    //! \brief the tolerance of the radius of convergence estimate
    const real tol;
  };  // end of struct InteriorPointContactANMStep

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX */