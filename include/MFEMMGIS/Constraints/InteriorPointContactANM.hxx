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
#include <memory>
#include <optional>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

namespace mfem_mgis {

  /*!
   * \brief the linear model seam of the Asymptotic Numerical Method
   * continuation of the contact-friction SOCCP path (issue #599, phase 3)
   *
   * The continuation step (`InteriorPointContactANMStep`) and the
   * continuation loop (`InteriorPointContactANMContinuation`) are written
   * against this seam: the sequential bilinear system
   * (`InteriorPointContactANMSystem`) and the parallel coupled system
   * implement it, as the Mehrotra iteration does through
   * `InteriorPointContactModel`. The reduction hooks (`dot`, `squaredNorm`,
   * `infNorm`, `isFeasible`) are the identity in sequential computations and
   * the global reductions in parallel computations, so that the scalar
   * arithmetic of the recurrence — the barrier coefficients, the scaling and
   * the radius — is the same on every process.
   * \see InteriorPointContactModel, ipm-soccp-spec.md
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactANMModel {
    //! \brief destructor
    virtual ~InteriorPointContactANMModel() = default;
    /*!
     * \brief the number of entries of the state vector
     * \return the state size
     */
    [[nodiscard]] virtual std::size_t stateSize() const noexcept = 0;
    /*!
     * \brief the residual of the system: `R(x, tau) = A x + b + Q(x, x) - tau F`
     * \param[in] x: the state vector
     * \param[in] tau: the barrier parameter
     * \param[out] out: the residual, of the state layout
     */
    virtual void residual(const mfem::Vector& x, const real tau,
                          mfem::Vector& out) const = 0;
    /*!
     * \brief the bilinear part of the system: `Q(x, xtilde)`
     * \param[in] x: the first state vector
     * \param[in] xtilde: the second state vector
     * \param[out] out: the bilinear part, of the state layout
     */
    virtual void bilinearPart(const mfem::Vector& x,
                              const mfem::Vector& xtilde,
                              mfem::Vector& out) const = 0;
    /*!
     * \brief the barrier vector `F`: the unit of the Jordan algebra in the
     * Jordan row of each node, zero elsewhere
     * \param[out] out: the barrier vector, of the state layout
     */
    virtual void barrierVector(mfem::Vector& out) const = 0;
    /*!
     * \brief assemble and factorize the jacobian of the system at `x`: the
     * factorization is reused by the successive `solve` calls of the
     * recurrence, at every order. The factorization is an internal cache:
     * the method is const.
     * \param[in] ctx: execution context
     * \param[in] x: the state at which the jacobian is computed
     * \return false if the assembly or the factorization failed
     */
    [[nodiscard]] virtual bool factorize(Context& ctx,
                                         const mfem::Vector& x) const = 0;
    /*!
     * \brief solve the linear system with the factorization of `factorize`
     * \param[in] rhs: the right-hand side
     * \param[out] delta: the solution
     * \return false if the solve failed
     */
    [[nodiscard]] virtual bool solve(const mfem::Vector& rhs,
                                     mfem::Vector& delta) const = 0;
    /*!
     * \brief the global dot product of two state vectors
     * \param[in] a: the first vector
     * \param[in] b: the second vector
     * \return the dot product
     */
    [[nodiscard]] virtual real dot(const mfem::Vector& a,
                                   const mfem::Vector& b) const = 0;
    /*!
     * \brief the global squared Euclidean norm of a state vector
     * \param[in] v: the vector
     * \return the squared norm
     */
    [[nodiscard]] virtual real squaredNorm(const mfem::Vector& v) const = 0;
    /*!
     * \brief the global maximum absolute entry of a residual vector
     * \param[in] r: the residual
     * \return the maximum absolute entry
     */
    [[nodiscard]] virtual real infNorm(const mfem::Vector& r) const = 0;
    /*!
     * \brief true if the state is feasible: `s` positive and, at each node
     * owned by the process, the reaction and kinematic cone vectors strictly
     * in the cone. In parallel computations the flag is the global
     * conjunction.
     * \param[in] x: the state, of the state layout
     * \return the feasibility flag
     */
    [[nodiscard]] virtual bool isFeasible(const mfem::Vector& x) const = 0;
    /*!
     * \brief the greatest step fraction in [0, 1] keeping the state
     * feasible: the cone blocks through `InteriorPointContact::
     * fractionToBoundary` and the positivity of `s`
     * \param[in] x: the current state
     * \param[in] delta: the correction direction
     * \return the step fraction
     */
    [[nodiscard]] virtual real coneStepLimit(const mfem::Vector& x,
                                             const mfem::Vector& delta) const = 0;
  };  // end of struct InteriorPointContactANMModel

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
  struct InteriorPointContactANMSystem : public InteriorPointContactANMModel {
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
    [[nodiscard]] std::size_t stateSize() const noexcept override {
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
                      mfem::Vector& out) const override;
    /*!
     * \brief the barrier vector `F`: the unit of the Jordan algebra in the
     * Jordan row of each node, zero elsewhere
     * \param[out] out: the barrier vector, of the state layout
     */
    void barrierVector(mfem::Vector& out) const override;
    /*!
     * \brief the residual of the system: `R(x, tau) = A x + b + Q(x, x) - tau
     * F`
     * \param[in] x: the state vector
     * \param[in] tau: the barrier parameter
     * \param[out] out: the residual, of the state layout
     */
    void residual(const mfem::Vector& x,
                  const real tau,
                  mfem::Vector& out) const override;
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
    // the `InteriorPointContactANMModel` interface: the factorization shared
    // by the orders of the recurrence and the sequential reductions, which
    // are the identity
    [[nodiscard]] bool factorize(Context& ctx,
                                 const mfem::Vector& x) const override;
    [[nodiscard]] bool solve(const mfem::Vector& rhs,
                             mfem::Vector& delta) const override;
    [[nodiscard]] real dot(const mfem::Vector& a,
                           const mfem::Vector& b) const override;
    [[nodiscard]] real squaredNorm(const mfem::Vector& v) const override;
    [[nodiscard]] real infNorm(const mfem::Vector& r) const override;
    [[nodiscard]] bool isFeasible(const mfem::Vector& x) const override;
    [[nodiscard]] real coneStepLimit(const mfem::Vector& x,
                                     const mfem::Vector& delta) const override;
    //! \brief the jacobian of the recurrence: assembled by `factorize`,
    //! reused by the successive `solve` calls of all the orders. It is an
    //! internal cache: `factorize` is const
    mutable mfem::SparseMatrix anm_J;
    //! \brief the factorization of `anm_J`
    mutable std::unique_ptr<mfem::Solver> anm_ls;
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
    InteriorPointContactANMStep(const InteriorPointContactANMModel& sys_,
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
    const InteriorPointContactANMModel& sys;
    //! \brief the expansion order
    const size_type N;
    //! \brief the tolerance of the radius of convergence estimate
    const real tol;
  };  // end of struct InteriorPointContactANMStep

  /*!
   * \brief the Asymptotic Numerical Method continuation of the contact-friction
   * SOCCP path (issue #599, phase 3)
   *
   * This implements Algorithm 3 of the paper: starting from an expansion
   * point `(x0, tau0)`, it follows the central path toward the exact
   * complementarity `tau -> 0` by a sequence of ANM steps
   * (`InteriorPointContactANMStep`) and series evaluations. At each step the
   * series is evaluated at `delta a_max`, the direction `delta` is set from
   * the sign of the first-order term so that the barrier decreases, and if
   * the barrier becomes negative the root of `tau(a)` is found (the
   * solution of the problem). A step is accepted when the ANM point is
   * feasible (`s` positive, `(rt, wt)` in the cones): the residual with
   * respect to the shifted system of eq. (48) is a diagnostic of the path
   * following, not an acceptance gate, because the series truncation error
   * sets a floor above any tight tolerance and a gate at that floor rejects
   * accurate steps and traps the continuation in a roll-back loop on the
   * same expansion point. The raw residual drives the success test, which is
   * met when the path approaches the exact complementarity, and the best
   * point (the smallest residual seen) is returned when the continuation
   * does not reach the solution. An infeasible ANM point triggers a roll-back
   * to the last accepted point, refined by a cone-guarded Newton iteration at
   * fixed `tau`.
   * \see InteriorPointContactANMStep, ipm-soccp-spec.md
   */
  struct InteriorPointContactANMContinuation {
    /*! \brief the parameters of the continuation (the inputs of Algorithm 3) */
    struct Parameters {
      //! \brief the convergence tolerance: an error (eq. (38)) below it
      //! declares the solution; it is also the Newton tolerance of the
      //! refinement
      real tol;
      //! \brief the expansion order of the ANM steps
      size_type N;
      //! \brief the initial scaling parameter of the arc-length constraint
      real kappa0;
      //! \brief the maximum barrier parameter: the continuation stops above it
      real tauMax;
      //! \brief the maximum number of continuation steps
      size_type maxSteps;
      //! \brief the maximum number of Newton iterations of the refinement
      size_type newtonMaxIter;
    };
    //! \brief the result of the continuation
    struct Result {
      //! \brief the final state, of the state layout
      mfem::Vector x;
      //! \brief the final barrier parameter
      real tau;
      //! \brief true when the path reached the exact complementarity within
      //! the convergence tolerance
      bool success;
      //! \brief the number of continuation steps performed
      size_type steps;
    };
    /*!
     * \brief constructor
     * \param[in] sys_: the bilinear system of the continuation
     * \param[in] params_: the parameters of the continuation
     */
    InteriorPointContactANMContinuation(
        const InteriorPointContactANMModel& sys_, const Parameters& params_)
        : sys(sys_), params(params_) {}
    /*!
     * \brief evaluate the truncated series at `a` (Horner's scheme)
     * \param[in] xs: the state coefficients `x_k`, of the state layout,
     * k = 1..N
     * \param[in] taus: the barrier coefficients `tau_k`, k = 1..N
     * \param[in] x0: the state at the expansion point
     * \param[in] tau0: the barrier at the expansion point
     * \param[in] a: the path parameter
     * \param[out] x_out: the state `x0 + sum_{k>=1} a^k x_k`
     * \param[out] tau_out: the barrier `tau0 + sum_{k>=1} a^k tau_k`
     */
    static void evalSeries(const std::vector<mfem::Vector>& xs,
                           const std::vector<real>& taus,
                           const mfem::Vector& x0,
                           const real tau0,
                           const real a,
                           mfem::Vector& x_out,
                           real& tau_out);
    /*!
     * \brief find the root of `tau(a) = tau0 + sum_{k>=1} a^k tau_k` in
     * `(aLo, aHi)` by bisection, the endpoint values having opposite signs
     * \param[in] taus: the barrier coefficients
     * \param[in] tau0: the barrier at the expansion point
     * \param[in] aLo: the lower end of the bracket, where the barrier is
     * positive
     * \param[in] aHi: the upper end of the bracket, where the barrier is
     * negative
     * \param[in] maxIter: the maximum number of bisection iterations
     * \param[in] tol: the tolerance on the bracket width
     * \return the root, or an empty optional if the bracket does not straddle
     * a sign change
     */
    static std::optional<real> findTauRoot(const std::vector<real>& taus,
                                           const real tau0,
                                           const real aLo,
                                           const real aHi,
                                           const size_type maxIter,
                                           const real tol);
    /*!
     * \brief true if the state is feasible: `s` positive and, at each node,
     * `(rt, wt)` in the cone (strictly, the normal component positive and the
     * cone determinant positive)
     * \param[in] x: the state, of the state layout
     * \return the feasibility flag
     */
    [[nodiscard]] bool isFeasible(const mfem::Vector& x) const;
    /*!
     * \brief refine the state at a fixed barrier by a cone-guarded Newton
     * iteration: at each iteration the Newton correction of `R(., tau)` is
     * scaled down so that the state remains feasible
     * \param[in] ctx: execution context
     * \param[in] x: the state to refine
     * \param[in] tau: the fixed barrier parameter
     * \return the refined state, or an empty optional if the Newton iterations
     * were exhausted without reducing the residual below the convergence
     * tolerance
     */
    [[nodiscard]] std::optional<mfem::Vector> refine(Context& ctx,
                                                     const mfem::Vector& x,
                                                     const real tau) const;
    /*!
     * \brief run the continuation (Algorithm 3)
     * \param[in] ctx: execution context
     * \param[in] x0: the initial state, the expansion point of the first
     * ANM step: the driver's starting point when the continuation rescues a
     * stall
     * \param[in] tau0: the initial barrier parameter, strictly positive
     * \return the final state, the barrier, the success flag and the number
     * of steps, or an empty optional if the continuation could not start
     */
    [[nodiscard]] std::optional<Result> run(Context& ctx,
                                            const mfem::Vector& x0,
                                            const real tau0) const;
    //! \brief the bilinear system of the continuation
    const InteriorPointContactANMModel& sys;
    //! \brief the parameters of the continuation
    Parameters params;
  };  // end of struct InteriorPointContactANMContinuation

  /*!
   * \brief a globalized Newton polish of the contact-friction SOCCP solution
   *
   * The non-smooth Newton stage of the siconos reference: it refines an
   * approximate solution of the contact-friction problem by a globalized
   * Newton iteration on the system at a fixed barrier. Near a degenerate
   * contact configuration the central path grazes the cone boundary and the
   * path following (the interior point driver, the Asymptotic Numerical
   * Method continuation) stalls or diverges; a plain Newton iteration on the
   * system stalls the same way, because the Newton step can increase the
   * residual. A backtracking line search on the residual globalizes the
   * iteration, and the fraction to the cone boundary keeps the state
   * feasible. It settles the contacts the path following leaves undecided.
   * \see InteriorPointContactANMContinuation, ipm-soccp-spec.md
   */
  struct InteriorPointContactPolish {
    /*! \brief the parameters of the polish */
    struct Parameters {
      //! \brief the maximum number of Newton iterations
      size_type maxIter;
      //! \brief the convergence tolerance on the residual of the system
      real tol;
      //! \brief the initial step of the backtracking line search
      real alpha0;
      //! \brief the reduction factor of the line search when the residual does
      //! not decrease
      real alphaReduce;
      //! \brief the minimum step of the line search: below it the iteration
      //! has stalled
      real alphaMin;
    };
    /*! \brief the result of the polish */
    struct Result {
      //! \brief the refined state, of the state layout
      mfem::Vector x;
      //! \brief the residual of the system at the return
      real residual;
      //! \brief true when the residual is below the convergence tolerance
      bool converged;
      //! \brief the number of iterations performed
      size_type iterations;
    };
    /*!
     * \brief constructor
     * \param[in] sys_: the system to polish
     * \param[in] params_: the parameters of the polish
     */
    InteriorPointContactPolish(const InteriorPointContactANMModel& sys_,
                               const Parameters& params_)
        : sys(sys_), params(params_) {}
    /*!
     * \brief polish the state at a fixed barrier by a globalized Newton
     * iteration
     * \param[in] ctx: execution context
     * \param[in] x0: the state to refine
     * \param[in] tau: the fixed barrier parameter
     * \return the result: the refined state, its residual, the convergence
     * flag and the number of iterations
     */
    [[nodiscard]] Result run(Context& ctx, const mfem::Vector& x0,
                             const real tau) const;
    //! \brief the system to polish
    const InteriorPointContactANMModel& sys;
    //! \brief the parameters of the polish
    Parameters params;
  };  // end of struct InteriorPointContactPolish

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX */