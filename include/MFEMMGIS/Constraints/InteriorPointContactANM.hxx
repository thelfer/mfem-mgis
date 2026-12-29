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
#include <limits>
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
     * \brief the residual of the system: `R(x, tau) = A x + b + Q(x, x) - tau
     * F`
     * \param[in] x: the state vector
     * \param[in] tau: the barrier parameter
     * \param[out] out: the residual, of the state layout
     */
    virtual void residual(const mfem::Vector& x,
                          const real tau,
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
     * \param[in] lambda: the Levenberg-Marquardt regularization added to the
     * diagonal of the jacobian before the factorization (damped Newton). It
     * is zero for the plain Newton step; the polish increases it when the
     * Newton step does not decrease the residual, so that a singular or
     * ill-conditioned jacobian (the degenerate contacts, where the Jordan and
     * Hadamard blocks vanish) still yields a usable descent direction
     * \return false if the assembly or the factorization failed
     */
    [[nodiscard]] virtual bool factorize(Context& ctx,
                                         const mfem::Vector& x,
                                         real lambda = 0.0) const = 0;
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
    [[nodiscard]] virtual real coneStepLimit(
        const mfem::Vector& x, const mfem::Vector& delta) const = 0;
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
     * `s . stilde - wt_T . wttilde_T`: the non-smooth equation is cast as a
     * difference of products so that the series expansion of the continuation
     * is smooth at zero slip. The tangential dot product is the polarization
     * of the quadratic part `|wt_T|^2` (the unique symmetric bilinear form
     * whose diagonal is `s^2 - |wt_T|^2`): the product of the tangential
     * norms would agree on the diagonal but is not bilinear, and the Taylor
     * recurrence computes the coefficients of the path only with the
     * polarization.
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
     * \param[in] lambda: the Levenberg-Marquardt regularization added to the
     * diagonal (damped Newton); zero for the plain jacobian
     *
     * The blocks are those of `jacobianApply`: the equilibrium and the
     * kinematic rows are constant, the Jordan rows carry the arrow matrices
     * `Arw(wt)` and `Arw(rt)` of the state at `x` and the Hadamard rows
     * carry twice the tangential part of `wt` and `2 diag(s)`. The matrix
     * is exposed for the Taylor recurrence of the continuation, which
     * solves the linear systems of all the orders with a single
     * factorization of this matrix, see `InteriorPointContactANMStep`
     */
    void jacobianMatrix(const mfem::Vector& x,
                        mfem::SparseMatrix& out,
                        real lambda = 0.0) const;
    // the `InteriorPointContactANMModel` interface: the factorization shared
    // by the orders of the recurrence and the sequential reductions, which
    // are the identity
    [[nodiscard]] bool factorize(Context& ctx,
                                 const mfem::Vector& x,
                                 real lambda = 0.0) const override;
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
      //! \brief the success tolerance: an error (eq. (38)) below it declares
      //! the solution
      real tol;
      //! \brief the series tolerance of the radius estimate: the radius is
      //! the path parameter at which the last Taylor term is this fraction
      //! of the first (eq. (56)). It is tighter than the success tolerance
      //! (the paper and the siconos reference use 1e-16): a looser value
      //! makes the steps longer than the truncated series can carry, which
      //! floors the residual at the ANM points and collapses the radius
      real tolSeries;
      //! \brief the Newton tolerance of the refinement (the siconos reference
      //! refines to 1e-16): the fixed-tau Newton iteration that brings a
      //! roll-back point back to the central path
      real refineTol;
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
      //! \brief the agreement tolerance of the Pade step extension: when it
      //! is positive and the expansion order is at least 4, the
      //! [N-1/N-1] rational approximant of each step extends it beyond the
      //! polynomial radius; zero disables the extension (the polynomial step)
      real padeTol;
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
     * \brief derivative of the barrier series with respect to the path
     * parameter: `sum_{k>=1} k tau_k a^(k-1)`
     * \param[in] taus: the barrier coefficients `tau_k`, k = 1..N
     * \param[in] a: the path parameter
     * \return the derivative of `tau0 + sum_{k>=1} a^k tau_k` at `a`
     */
    static real tauSeriesDerivative(const std::vector<real>& taus,
                                    const real a);
    /*!
     * \brief find the first root of `tau(a) = tau0 + sum_{k>=1} a^k tau_k` in
     * `(aLo, aHi)`: the step is sampled, the first sign change of the barrier
     * is bisected then polished by a few Newton steps, as in the siconos
     * reference. A root pushed by the Newton polish to or beyond `aHi` is
     * rejected
     * \param[in] taus: the barrier coefficients
     * \param[in] tau0: the barrier at the expansion point
     * \param[in] aLo: the lower end of the bracket
     * \param[in] aHi: the upper end of the bracket
     * \param[in] maxIter: the maximum number of bisection iterations
     * \param[in] tol: the tolerance on the bracket width
     * \return the first root, or an empty optional if the barrier keeps its
     * sign over the step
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
     * were exhausted without reducing the residual below the refinement
     * tolerance (`Parameters::refineTol`)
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

   private:
    //! \brief one visited point of the continuation, for the roll-backs
    struct PathPoint {
      //! \brief the state, of the state layout
      mfem::Vector x;
      //! \brief the barrier parameter
      real tau;
      //! \brief the scaling parameter of the series recurrence
      real kappa;
      //! \brief the path direction in force at the point
      real direction;
    };
    //! \brief the mutable state of the continuation: the expansion point and
    //! its series management, the roll-back history, the path direction and
    //! the counters, and the best point seen so far
    struct PathState {
      //! \brief the expansion point, of the state layout
      mfem::Vector x;
      //! \brief the barrier parameter at the expansion point
      real tau = 0.0;
      //! \brief the scaling parameter of the series recurrence
      real kappa = 0.0;
      //! \brief the path direction (the sign of the step parameter)
      real direction = -1.0;
      //! \brief true until the first step has oriented the direction
      bool firstStep = true;
      //! \brief the number of steps performed
      size_type steps = 0;
      //! \brief the number of steps since the last roll-back
      size_type sinceRollBack = 0;
      //! \brief the number of consecutive steps without progress
      size_type stuck = 0;
      //! \brief the step at which the barrier monotony last changed
      size_type lastMonotonyChange = static_cast<size_type>(-1);
      //! \brief the smallest positive barrier seen so far
      real tauMinSeen = 0.0;
      //! \brief the visited points, for the roll-backs
      std::vector<PathPoint> history;
      //! \brief the window of the barrier parameters the steps started from
      std::vector<real> tauStarts;
      //! \brief the best state seen so far, by the residual of the system
      mfem::Vector xBest;
      //! \brief the barrier at the best state
      real tauBest = 0.0;
      //! \brief the residual of the system at the best state
      real bestResidual = std::numeric_limits<real>::infinity();
    };
    /*!
     * \brief record a state as the best seen so far when its residual is the
     * smallest one
     * \param[in,out] state: the continuation state
     * \param[in] x: the state, of the state layout
     * \param[in] tau: its barrier parameter
     * \param[in] residual: the residual of the system at the state
     */
    void noteBest(PathState& state,
                  const mfem::Vector& x,
                  const real tau,
                  const real residual) const;
    /*!
     * \brief record the barrier a step starts from in the replay window and
     * report whether it was already used within it (a replayed cycle)
     * \param[in,out] state: the continuation state
     * \param[in] tau: the barrier at the start of the step
     * \return true when the barrier was already used within the window
     */
    [[nodiscard]] bool noteTauStart(PathState& state, const real tau) const;
    /*!
     * \brief extend the polynomial step by the [N-1/N-1] Pade approximant of
     * its series: when the extension is accepted (the Pade point feasible and
     * its residual not much larger than the polynomial point's, the step
     * length brought back towards 1 otherwise) the point is replaced and the
     * Pade barrier derivative returned
     * \param[in] ctx: execution context
     * \param[in] xs: the state Taylor coefficients of the step
     * \param[in] taus: the barrier Taylor coefficients of the step
     * \param[in] x: the state at the expansion point
     * \param[in] tau: the barrier at the expansion point
     * \param[in] a: the signed polynomial step
     * \param[in,out] x_anm: the state at the ANM point, replaced by the Pade
     * point when the extension is accepted
     * \param[in,out] tau_anm: the barrier at the ANM point, replaced when the
     * extension is accepted
     * \param[in,out] R: residual workspace
     * \return the barrier derivative at the Pade point when the extension is
     * accepted, an empty optional otherwise (the polynomial point is kept)
     */
    [[nodiscard]] std::optional<real> padeExtend(
        Context& ctx,
        const std::vector<mfem::Vector>& xs,
        const std::vector<real>& taus,
        const mfem::Vector& x,
        const real tau,
        const real a,
        mfem::Vector& x_anm,
        real& tau_anm,
        mfem::Vector& R) const;
    /*!
     * \brief update the monotony management of the barrier: the sign of the
     * derivative at the end of the step against the one at its start; the
     * first change asks for a roll-back, a change seen at the next step
     * confirms a turning point of the path and reverses the direction
     * \param[in,out] state: the continuation state
     * \param[in] taus: the barrier Taylor coefficients of the step
     * \param[in] tauDer: the barrier derivative at the evaluation point
     * \return true when the step must be rolled back
     */
    [[nodiscard]] bool updateMonotony(PathState& state,
                                      const std::vector<real>& taus,
                                      const real tauDer) const;
    /*!
     * \brief try the root finding: when the barrier became negative or the
     * state left the cones, the solution of the problem is the first root of
     * the barrier series; the best point is updated and the convergence test
     * applied at the root
     * \param[in,out] state: the continuation state
     * \param[in] xs: the state Taylor coefficients of the step
     * \param[in] taus: the barrier Taylor coefficients of the step
     * \param[in] a: the signed polynomial step
     * \param[in] x_anm: the state at the ANM point
     * \param[in] tau_anm: the barrier at the ANM point
     * \param[in,out] R: residual workspace
     * \return the success result when the root reaches the convergence
     * tolerance, an empty optional otherwise
     */
    [[nodiscard]] std::optional<Result> tryRootFind(
        PathState& state,
        const std::vector<mfem::Vector>& xs,
        const std::vector<real>& taus,
        const real a,
        const mfem::Vector& x_anm,
        const real tau_anm,
        mfem::Vector& R) const;
    /*!
     * \brief push the step point onto the history, run the round-off progress
     * test and the stuck counter, and apply the stopping criteria (the radius
     * collapsed, the barrier turned back well above its smallest positive
     * value, the maximum barrier exceeded)
     * \param[in,out] state: the continuation state
     * \param[in] x_anm: the state at the ANM point
     * \param[in] tau_anm: the barrier at the ANM point
     * \param[in] amax: the radius of convergence of the step
     * \param[in] replayed: true when the step started from a barrier already
     * used within the replay window
     * \return true when the continuation must stop (the best point is
     * returned by the caller)
     */
    [[nodiscard]] bool manageStep(PathState& state,
                                  const mfem::Vector& x_anm,
                                  const real tau_anm,
                                  const real amax,
                                  const bool replayed) const;
    /*!
     * \brief decide and run the fate of the step point: roll back to an
     * earlier history point (the monotony change, the periodic trigger, the
     * negative barrier or the cone exit), brought to the central path by the
     * fixed-tau refinement, or accept it
     * \param[in] ctx: execution context
     * \param[in,out] state: the continuation state
     * \param[in] monotonyRollBack: true when the monotony management asks
     * for a roll-back
     * \param[in] res_anm: the residual at the ANM point
     * \param[in] x_anm: the state at the ANM point
     * \param[in] tau_anm: the barrier at the ANM point
     * \return false when the roll-backs did not give a point inside the cones
     * (the continuation stops, the best point is returned by the caller)
     */
    [[nodiscard]] bool rollBackOrAccept(Context& ctx,
                                        PathState& state,
                                        const bool monotonyRollBack,
                                        const real res_anm,
                                        const mfem::Vector& x_anm,
                                        const real tau_anm) const;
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
      //! \brief the first Levenberg-Marquardt regularization: when the plain
      //! Newton step (zero regularization) does not yield a residual-decreasing
      //! step, the jacobian diagonal is shifted by this amount and the step
      //! retried (the degenerate contacts make the plain jacobian singular or
      //! ill-conditioned)
      real lambdaStart;
      //! \brief the growth factor of the regularization each time the step is
      //! retried without success
      real lambdaGrowth;
      //! \brief the maximum number of regularization retries per iteration:
      //! when they are all exhausted without a decreasing step, the polish has
      //! stalled
      size_type lmMaxRegularization;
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
    [[nodiscard]] Result run(Context& ctx,
                             const mfem::Vector& x0,
                             const real tau) const;
    //! \brief the system to polish
    const InteriorPointContactANMModel& sys;
    //! \brief the parameters of the polish
    Parameters params;
  };  // end of struct InteriorPointContactPolish

  /*!
   * \brief the Pade step extension of the Asymptotic Numerical Method
   * continuation (issue #599, phase 3)
   *
   * The Taylor series of a path step is truncated at the expansion order N
   * and evaluated up to its radius of convergence; near a degenerate contact
   * configuration the series diverges at a small radius and the step is
   * tiny. The Pade extension replaces the truncated polynomial by a
   * [N-1/N-1] rational approximant of the same series, which extends the
   * valid radius: the approximant is built from the series coefficients by a
   * Gram-Schmidt orthogonalization of the scaled terms, the denominators of
   * the [N/N-1] and [N-1/N-1] approximants being read from the triangular
   * factor, and the step length is the largest t for which the two
   * approximants agree within the tolerance and their denominators stay
   * positive. This is the siconos `anm_pade_*` stage, the mechanism that
   * keeps the continuation following the path on the Chute class.
   * \see InteriorPointContactANMStep, InteriorPointContactANMContinuation,
   * ipm-soccp-spec.md
   */
  struct InteriorPointContactANMPade {
    /*! \brief the parameters of the Pade extension */
    struct Parameters {
      //! \brief the expansion order of the series: at least 4, the Pade
      //! approximant of a series truncated below that order being undefined
      size_type N;
      //! \brief the agreement tolerance of the two approximants: the step
      //! length is the largest t with |P_N(t) - P_{N-1}(t)| below
      //! `tol |P_N(t) - x_0|`
      real tol;
      //! \brief the maximum step length ratio scanned, in units of the
      //! polynomial radius
      real tMax;
      //! \brief the geometric ratio of the scan of the step length
      real tRatio;
      //! \brief the number of shortening iterations of the safeguard: the
      //! step length is brought back towards 1 while the Pade point is not
      //! feasible or its residual too large
      size_type shorten;
    };
    /*! \brief the result of the evaluation of the approximant */
    struct Result {
      //! \brief the state at the Pade point, of the state layout
      mfem::Vector x;
      //! \brief the barrier parameter at the Pade point
      real tau;
      //! \brief the derivative of the barrier with respect to the path
      //! parameter at the Pade point
      real tauDer;
      //! \brief the step length ratio at which the point was evaluated
      real t;
    };
    /*!
     * \brief constructor
     * \param[in] sys_: the bilinear system of the continuation, providing
     * the state size and the scalar reductions
     * \param[in] params_: the parameters of the Pade extension
     */
    InteriorPointContactANMPade(const InteriorPointContactANMModel& sys_,
                                const Parameters& params_)
        : sys(sys_), params(params_) {}
    /*!
     * \brief build the [N-1/N-1] approximant of the series of a step
     * \param[in] ctx: execution context
     * \param[in] xCoeffs: the state Taylor coefficients `x_k`, k = 1..N, of
     * the state layout
     * \param[in] tauCoeffs: the barrier Taylor coefficients `tau_k`,
     * k = 1..N
     * \param[in] x0: the state at the expansion point
     * \param[in] tau0: the barrier parameter at the expansion point
     * \param[in] h: the signed polynomial step, the direction times the
     * radius of convergence: the approximant is built on the scaled terms
     * `h^k x_k`
     * \return the largest valid step length t in units of h (the Pade step is
     * accepted when it is greater than 1), or 0 when the approximant could
     * not be built (a degenerate orthogonalization or a singular denominator)
     */
    [[nodiscard]] real build(Context& ctx,
                             const std::vector<mfem::Vector>& xCoeffs,
                             const std::vector<real>& tauCoeffs,
                             const mfem::Vector& x0,
                             const real tau0,
                             const real h);
    /*!
     * \brief evaluate the approximant at a step length ratio
     * \param[in] t: the step length in units of the polynomial step h
     * \return the result: the state, the barrier, the derivative of the
     * barrier with respect to the path parameter and the ratio
     */
    [[nodiscard]] Result eval(real t) const;
    //! \brief the bilinear system of the continuation
    const InteriorPointContactANMModel& sys;
    //! \brief the parameters of the Pade extension
    Parameters params;

   private:
    //! \brief the degree of the approximant, N - 1
    std::size_t ld = 0;
    //! \brief the signed polynomial step h the approximant was built on: the
    //! barrier derivative with respect to the path parameter divides by it
    real h = 0.0;
    //! \brief the scaled state terms `h^k x_k`, k = 0..N (x_0 unscaled)
    std::vector<mfem::Vector> y;
    //! \brief the scaled barrier terms `h^k tau_k`, k = 0..N
    std::vector<real> nu;
    //! \brief the orthonormal basis of the scaled terms `x_1 .. x_{N-1}`
    std::vector<mfem::Vector> Q;
    //! \brief the triangular factor of the orthogonalization, ld x ld,
    //! column major
    std::vector<real> R;
    //! \brief the denominator of the [N/N-1] approximant, degree ld
    std::vector<real> dN;
    //! \brief the denominator of the [N-1/N-1] approximant, degree ld - 1
    std::vector<real> dM;
    /*!
     * \brief the denominator polynomial D_L at t (Horner's scheme)
     * \param[in] d: the coefficients, of degree L
     * \param[in] L: the degree
     * \param[in] t: the evaluation point
     * \return the value of the polynomial
     */
    static real den(const std::vector<real>& d, const int L, const real t);
    /*!
     * \brief the weights `w_i = t^i D_{L-i}(t) / D_L(t)`, i = 1..L
     * \param[in] d: the coefficients of the denominator, of degree L
     * \param[in] L: the degree
     * \param[in] t: the evaluation point
     * \param[out] w: the weights, w[1..L]
     */
    static void weights(const std::vector<real>& d,
                        const int L,
                        const real t,
                        std::vector<real>& w);
    /*!
     * \brief the denominator of degree L from the triangular factor: it
     * solves `R[0:L, 0:L] beta = -c` by back substitution
     * \param[in] R: the triangular factor, ld x ld, column major
     * \param[in] ld: the stride of the factor
     * \param[in] L: the degree of the denominator
     * \param[in] c: the right-hand side, of length L
     * \param[out] d: the denominator, of degree L (d[0] = 1)
     * \return true when the triangular factor is non singular
     */
    static bool denominator(const std::vector<real>& R,
                            const std::size_t ld,
                            const int L,
                            const std::vector<real>& c,
                            std::vector<real>& d);
    /*!
     * \brief the norm of `sum_{i=1}^L c_i y_i`, read from the triangular
     * factor through the orthogonalization
     * \param[in] R: the triangular factor, ld x ld, column major
     * \param[in] ld: the stride of the factor
     * \param[in] L: the number of terms
     * \param[in] c: the coefficients, c[1..L]
     * \return the norm
     */
    static real norm(const std::vector<real>& R,
                     const std::size_t ld,
                     const int L,
                     const std::vector<real>& c);
  };  // end of struct InteriorPointContactANMPade

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX */