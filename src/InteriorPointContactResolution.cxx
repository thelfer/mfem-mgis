/*!
 * \file   src/InteriorPointContactResolution.cxx
 * \brief  This file implements the `InteriorPointContactResolution` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <mfem/linalg/operator.hpp>
#include <mfem/linalg/solvers.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ContactSchurReduction.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactANM.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief build a strictly feasible starting state with a given cone
     * pattern: the normal component is `normal`, the tangential components are
     * `rt_tangent` (reaction) and `wt_tangent` (kinematic), `s = |wt_T|`, and
     * the free displacement correction is the equilibrium-consistent
     * `du = A^-1 (B_t^T rt - res)`. With `(1, 0.1, 0.1)` it reproduces the
     * model's dimensionless starting point. It is the starting-point
     * constructor of the restart remedy (issue #599, phase 3): the paper
     * restarts the continuation "with another initial point" when the
     * trajectory from the standard point does not pass through zero barrier
     * (the degenerate contact configurations)
     * \param[in] A: the free structural tangent, `m x m`
     * \param[in] B_t: the rescaled contact rows, `nd x m`
     * \param[in] res: the structural residual without the contact loads
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \param[in] normal: the normal component of each cone block
     * \param[in] rt_tangent: the tangential component of the reaction block
     * \param[in] wt_tangent: the tangential component of the kinematic block
     * \param[out] state: the starting state, of the state layout
     */
    void buildRestartStartingState(const mfem::SparseMatrix& A,
                                   const mfem::SparseMatrix& B_t,
                                   const mfem::Vector& res,
                                   const int n,
                                   const int d,
                                   const real normal,
                                   const real rt_tangent,
                                   const real wt_tangent,
                                   mfem::Vector& state) {
      const std::size_t m = A.Width();
      const std::size_t nd = static_cast<std::size_t>(n) * d;
      state.SetSize(m + 2 * nd + n);
      state = 0.0;
      for (int i = 0; i != n; ++i) {
        state[m + static_cast<std::size_t>(i) * d + 0] = normal;
        state[m + nd + static_cast<std::size_t>(i) * d + 0] = normal;
        for (int k = 1; k != d; ++k) {
          state[m + static_cast<std::size_t>(i) * d + k] = rt_tangent;
          state[m + nd + static_cast<std::size_t>(i) * d + k] = wt_tangent;
        }
        state[m + 2 * nd + i] = InteriorPointContact::tangentialNorm(
            state.GetData() + m + static_cast<std::size_t>(i) * d, d);
      }
      // the free displacement correction: du = A^-1 (B_t^T rt - res)
      mfem::Vector tmp(m);
      B_t.MultTranspose(mfem::Vector(state.GetData() + m, nd), tmp);
      tmp -= res;
      const auto ls = makeInteriorPointContactLinearSolver();
      ls->SetOperator(A);
      mfem::Vector du(state.GetData(), m);
      ls->Mult(tmp, du);
      // ill-conditioning guard (SSNP157 ROLLING diagnosis, point 1): as in
      // InteriorPointContactExtendedModel::startingState, the structural
      // tangent A is near-singular when the structure is held by the contact
      // alone (the ROLLING stage releases the horizontal boundary condition)
      // and du = A^-1 (...) is then garbage (~1e14); every restart variant
      // shares that A, so every one of them falls back to du = 0 (a valid
      // strictly feasible start: du is an SOCCP unknown driven to equilibrium
      // during the iteration). Well-conditioned cases are unaffected.
      constexpr real amplification_limit = 1e8;
      bool du_ill_conditioned = false;
      for (int i = 0; i != du.Size(); ++i) {
        if (!std::isfinite(du[i])) {
          du_ill_conditioned = true;
          break;
        }
      }
      if (!du_ill_conditioned &&
          (du.Normlinf() > amplification_limit * tmp.Normlinf())) {
        du_ill_conditioned = true;
      }
      if (du_ill_conditioned) {
        du = 0.0;
      }
    }

    /*!
     * \brief run the Asymptotic Numerical Method continuation when the
     * Mehrotra driver stalled, and write the solution back into the driver
     * result (issue #599, phase 3)
     *
     * Following the paper, the continuation runs from the same starting point
     * as the driver (Algorithm 3): the dimensionless point of the cone blocks,
     * with the free displacement correction. The stalled iterate is not a
     * valid expansion point: it lies off the central path — its kinematic
     * residual is large at the stall — and the series coefficients explode
     * around it. The continuation follows the central path from the starting
     * point toward the exact complementarity `tau -> 0`, which is robust to
     * the non-monotone path sections that stall Mehrotra. The fallback is
     * safe: when the continuation does not reach the solution, the driver
     * result is left unchanged and its failure is reported by the caller.
     * \param[in] ctx: execution context
     * \param[in] A: the free structural tangent
     * \param[in] B_t: the rescaled contact rows
     * \param[in] res: the structural residual without the contact loads
     * \param[in] w_t: the gap-driven kinematic term
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \param[in] tol: the driver tolerance, reused as the ANM tolerance
     * \param[in] complementarity: the magnitude of the products in the
     * stopping test of the driver
     * \param[in, out] driver: the driver result, updated in place when the
     * continuation (or its polish) reaches the solution
     * \return true if the continuation reached the solution, or the
     * globalized Newton polish of its best point did
     */
    bool runANMFallback(Context& ctx,
                        const mfem::SparseMatrix& A,
                        const mfem::SparseMatrix& B_t,
                        const mfem::Vector& res,
                        const mfem::Vector& w_t,
                        const int n,
                        const int d,
                        const real tol,
                        const real complementarity,
                        InteriorPointContact::Result& driver) {
      const std::size_t m = A.Width();
      const std::size_t nd = static_cast<std::size_t>(n) * d;
      const InteriorPointContactExtendedModel start_model(A, B_t, res, w_t, n,
                                                          d);
      const InteriorPointContactANMSystem sys(A, B_t, res, w_t, n, d);
      // the restart remedy of the paper (the IPM-ANM failure analysis): for
      // certain problems that fail at high precision, the starting point of
      // the central path leads to a trajectory calculation that does not pass
      // through zero barrier, and the algorithm should be restarted with
      // another initial point. The series around the dimensionless start
      // diverges before the path is reached on the degenerate contact
      // configurations (the SSNP157 step-16 class: the residual pins and the
      // radius collapses within a few steps). The fallback therefore retries
      // the continuation from a small set of strictly feasible starting
      // points — the standard point first (the behaviour is unchanged when it
      // works), then the siconos opposite-sign tangential point, then a
      // rescaled point (the siconos starting-point scale). Each attempt is
      // bounded; the first that reaches the solution, directly or through the
      // polish, wins.
      struct StartingPoint {
        real normal;
        real rt_tangent;
        real wt_tangent;
      };
      const std::vector<StartingPoint> starts{
          {1.0, 0.1, 0.1},   // the standard dimensionless point
          {1.0, -0.1, 0.1},  // the siconos opposite-sign tangential point
          {10.0, 1.0, 1.0},  // a rescaled point (the siconos start scale)
      };
      // writes a state of the layout [du (m); rt (nd); wt (nd); s (n)] into
      // the driver result
      const auto state_size = m + 2 * nd + n;
      auto writeState = [&driver, m, nd, n](const mfem::Vector& x) {
        driver.du.SetSize(m);
        for (std::size_t i = 0; i != m; ++i) {
          driver.du[i] = x[i];
        }
        driver.rt.SetSize(nd);
        driver.wt.SetSize(nd);
        for (std::size_t i = 0; i != nd; ++i) {
          driver.rt[i] = x[m + i];
          driver.wt[i] = x[m + nd + i];
        }
        driver.s.SetSize(n);
        for (int i = 0; i != n; ++i) {
          driver.s[i] = x[m + 2 * nd + i];
        }
      };
      auto computeStoppingResidual = [&](const mfem::Vector& x) {
        auto r = mfem::Vector(static_cast<int>(state_size));
        start_model.residual(x, r);
        auto primary = real{};
        auto comp = real{};
        auto nonsmooth = real{};
        auto norm2 = real{};
        auto norm3 = real{};
        start_model.stoppingBlocks(r, primary, comp, nonsmooth, norm2, norm3);
        // the maxima ignore the values which are not numbers, the sums do not
        return std::isfinite(norm2 + norm3)
                   ? std::max({primary, nonsmooth, comp / complementarity})
                   : std::numeric_limits<real>::infinity();
      };
      // accepts a state: the driver result is written and the fallback
      // reports the convergence (the continuation and the polish outcomes
      // share it)
      auto accept = [&](const mfem::Vector& x, const size_type steps_done) {
        writeState(x);
        driver.converged = true;
        driver.failure.clear();
        driver.iterations = steps_done;
        driver.residual = computeStoppingResidual(x);
        return true;
      };
      // checks that a state is a solution: it must satisfy the stopping test of
      // the driver and be in the cones. The residual also vanishes outside of
      // the cones, where a node pulls the structure or penetrates the body
      auto isSolution = [&](const mfem::Vector& x) {
        if (!(computeStoppingResidual(x) <= tol)) {
          return false;
        }
        const auto tolerance =
            real{1e-8} * std::max(real{1}, static_cast<real>(x.Normlinf()));
        for (int i = 0; i != 2 * n; ++i) {
          const auto* const block = x.GetData() + m + i * d;
          if (block[0] <
              InteriorPointContact::tangentialNorm(block, d) - tolerance) {
            return false;
          }
        }
        for (int i = 0; i != n; ++i) {
          if (x[m + 2 * nd + i] < -tolerance) {
            return false;
          }
        }
        return true;
      };
      // the best-point acceptance (siconos: the polished point replaces the
      // interior point one when its error is the smallest seen, even above the
      // tolerance, and the solver reports it with a failure flag rather than
      // discarding it): the fallback keeps the best state it reached over the
      // starting-point attempts — the lowest polish residual at the exact
      // complementarity — and reports it when no attempt converged
      mfem::Vector bestPoint;
      real bestResidual = std::numeric_limits<real>::infinity();
      for (const auto& start : starts) {
        mfem::Vector x_start;
        buildRestartStartingState(A, B_t, res, n, d, start.normal,
                                  start.rt_tangent, start.wt_tangent, x_start);
        const real* rt_start = nullptr;
        const real* wt_start = nullptr;
        start_model.coneBlocks(x_start, rt_start, wt_start);
        const real tau_start = start_model.barrier(rt_start, wt_start);
        if ((tau_start <= 0.0) || (!std::isfinite(tau_start))) {
          continue;
        }
        // the parameters are aligned with the paper and the siconos reference
        // (audit II, finding B.3.8): the expansion order is the paper's 25
        // (with smaller series the accuracy is insufficient), the series
        // tolerance of the radius estimate and the refinement tolerance are
        // the siconos 1e-16 (separate from the success tolerance, which is
        // the driver's inner tolerance: the outer Newton loop re-linearizes
        // and re-runs the resolution), and the refinement is capped at the
        // siconos 10 Newton iterations. tauMax scales with the starting
        // barrier.
        const InteriorPointContactANMContinuation::Parameters anm_params{
            /*tol=*/tol,
            /*tolSeries=*/1e-16,
            /*refineTol=*/1e-16,
            /*N=*/25,
            /*kappa0=*/1.0,
            /*tauMax=*/10.0 * tau_start,
            /*maxSteps=*/300,
            /*newtonMaxIter=*/10,
            /*padeTol=*/1e-6};
        // the Pade tolerance is the siconos default: the largest step where
        // the approximants of orders N and N-1 agree to this tolerance
        // relative to the increment, which extends the step by 2 to 3.4
        // times the polynomial radius on the Chute class
        const InteriorPointContactANMContinuation cont(sys, anm_params);
        const auto anm = cont.run(ctx, x_start, tau_start);
        if (!anm) {
          continue;  // the continuation could not start from this point
        }
        if (anm->success &&
            (static_cast<std::size_t>(anm->x.Size()) == state_size) &&
            isSolution(anm->x)) {
          // the continuation reached the solution
          return accept(anm->x, anm->steps);
        }
        // the path following did not reach the solution: the globalized Newton
        // polish (the siconos NSN stage) refines the continuation's best point
        // at the exact complementarity (tau = 0) where the series diverged or
        // the barrier stalled, settling the contacts the path following leaves
        // undecided
        const InteriorPointContactPolish::Parameters polish_params{
            /*maxIter=*/300,          /*tol=*/tol,
            /*alpha0=*/1.0,           /*alphaReduce=*/0.5,
            /*alphaMin=*/1e-12,
            /*lambdaStart=*/1e-6,     /*lambdaGrowth=*/10.0,
            /*lmMaxRegularization=*/8};
        const InteriorPointContactPolish polish(sys, polish_params);
        const auto polished = polish.run(ctx, anm->x, 0.0);
        if (polished.converged &&
            (static_cast<std::size_t>(polished.x.Size()) == state_size) &&
            isSolution(polished.x)) {
          return accept(polished.x, anm->steps);
        }
        // the polish did not converge either: keep the improved state as the
        // best point seen (the best-point acceptance), to be reported when no
        // attempt reaches the solution
        if ((static_cast<std::size_t>(polished.x.Size()) == state_size) &&
            (polished.residual < bestResidual)) {
          bestResidual = polished.residual;
          bestPoint = polished.x;
        }
      }
      // no starting point reached the solution: report the best state the
      // fallback reached (the siconos failure-with-best-point semantics)
      // instead of leaving the untouched driver result behind
      if (bestPoint.Size() > 0) {
        writeState(bestPoint);
        driver.converged = false;
        driver.residual = bestResidual;
        driver.failure =
            "the contact-friction interior point resolution did not converge: "
            "the best state reached by the path following and its polish is "
            "retained";
      }
      return false;
    }  // end of runANMFallback

  }  // namespace

  InteriorPointContactScaling::InteriorPointContactScaling(
      const mfem::Vector& diagonal,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& res,
      const mfem::Vector& w_t,
      const int d,
      const std::function<real(const real)>& maximum)
      : factors(diagonal.Size()) {
    auto k = real{};
    for (int i = 0; i != B_t.NumNonZeroElems(); ++i) {
      k = std::max(k, std::abs(diagonal[B_t.GetJ()[i]]));
    }
    k = maximum(k);
    // the diagonal is null if the structure has no stiffness
    this->stiffness = k > 0 ? k : real{1};
    auto residual_length = real{};
    for (int i = 0; i != diagonal.Size(); ++i) {
      const auto ki = std::max(this->stiffness, std::abs(diagonal[i]));
      this->factors[i] = std::sqrt(this->stiffness / ki);
      residual_length = std::max(residual_length, std::abs(res[i]) / ki);
    }
    auto penetration = real{};
    auto gap = real{};
    auto slip = real{};
    for (int i = 0; i != w_t.Size(); i += d) {
      penetration = std::max(penetration, -w_t[i]);
      gap = std::max(gap, w_t[i]);
      slip = std::max(
          slip, InteriorPointContact::tangentialNorm(w_t.GetData() + i, d));
    }
    const auto l =
        maximum(std::max({residual_length, penetration, slip, gap / real{10}}));
    // the solution is null if the structure is not loaded
    this->length = l > 0 ? l : real{1};
    // the contact forces balance the residual, or the forces created by the
    // correction of the penetrations, which are smaller than the product of the
    // characteristic stiffness and of the penetrations
    const auto r = std::clamp(
        maximum(std::max(residual_length, penetration / 100)) / this->length,
        real{1e-8}, real{1});
    // the terms of the products of a node which slides are of the order of `r`:
    // the lower bound, proportional to `r`, keeps the tolerance above their
    // round-off errors and below the one of
    // `RigidBodyUnilateralContact::areInteriorPointContactLawsSatisfied`
    this->complementarity = r * std::max(r, real{1e-4});
  }  // end of InteriorPointContactScaling::InteriorPointContactScaling

  real InteriorPointContactScaling::getStiffness() const noexcept {
    return this->stiffness;
  }  // end of InteriorPointContactScaling::getStiffness

  const mfem::Vector& InteriorPointContactScaling::getFactors() const noexcept {
    return this->factors;
  }  // end of InteriorPointContactScaling::getFactors

  real InteriorPointContactScaling::getComplementarity() const noexcept {
    return this->complementarity;
  }  // end of InteriorPointContactScaling::getComplementarity

  void InteriorPointContactScaling::scale(mfem::Vector& res,
                                          mfem::Vector& w_t) const {
    res *= this->factors;
    res /= this->stiffness * this->length;
    w_t /= this->length;
  }  // end of InteriorPointContactScaling::scale

  void InteriorPointContactScaling::unscale(
      InteriorPointContact::Result& result) const {
    // the displacement correction is not computed by the reduced route
    if (result.du.Size() == this->factors.Size()) {
      result.du *= this->factors;
      result.du *= this->length;
    }
    result.rt *= this->stiffness * this->length;
    result.wt *= this->length;
    result.s *= this->length;
  }  // end of InteriorPointContactScaling::unscale

  InteriorPointContact::Result
  InteriorPointContactResolution::solveFromSeveralStartingPoints(
      Context& ctx,
      const InteriorPointContactModel& model,
      const int n,
      const int d,
      const real tol,
      const InteriorPointContact::Parameters& params,
      const bool track,
      const std::size_t max_iter) {
    auto result = InteriorPointContact::Result{};
    // factors applied to the starting point and to the tangential parts of its
    // reactions
    constexpr auto factors = std::array<std::array<real, 2>, 6>{
        {{1, 1}, {10, 1}, {1, -1}, {0.1, 1}, {100, 1}, {10, -1}}};
    for (const auto& [point, friction] : factors) {
      auto p = params;
      p.starting_point *= point;
      p.starting_friction *= friction;
      result = InteriorPointContact::solve(ctx, model, n, d, tol, p, track,
                                           max_iter / factors.size());
      if (result.converged) {
        break;
      }
    }
    return result;
  }  // end of InteriorPointContactResolution::solveFromSeveralStartingPoints

  void InteriorPointContactResolution::mapBack(Result& result,
                                               const mfem::SparseMatrix& B_t,
                                               const int d,
                                               const real mu) {
    // the reactions carry the normal force in their scalar component and the
    // friction force divided by mu in their tangential components
    const auto n = result.driver.rt.Size() / d;
    result.rt = result.driver.rt;
    result.P.SetSize(n);
    result.T.SetSize(n * (d - 1));
    for (int i = 0; i != n; ++i) {
      result.P[i] = result.rt[i * d + 0];
      for (int j = 1; j != d; ++j) {
        result.T[i * (d - 1) + (j - 1)] = mu * result.rt[i * d + j];
      }
    }
    // the contact action of the body on the structure and the displacement
    // correction of the linearized problem
    result.load.SetSize(B_t.Width());
    B_t.MultTranspose(result.rt, result.load);
    result.du = result.driver.du;
  }  // end of InteriorPointContactResolution::mapBack

  InteriorPointContactResolution::Result InteriorPointContactResolution::solve(
      Context& ctx,
      mfem::Solver& ls,
      const mfem::SparseMatrix& A,
      const mfem::Vector& res,
      const int d,
      const real mu,
      const std::vector<mfem::Vector>& normals,
      const std::vector<std::vector<int>>& node_dofs,
      const std::vector<real>& gaps,
      const std::vector<mfem::Vector>& slips,
      const real tol,
      const InteriorPointContact::Parameters& params,
      const bool track,
      const std::size_t max_iter,
      const Route route) {
    Result result;
    const auto N = A.Height();
    const auto n = static_cast<int>(normals.size());
    if ((N <= 0) || (A.Width() != N) || (res.Size() != N) || (d <= 0) ||
        (static_cast<int>(node_dofs.size()) != n) ||
        (static_cast<int>(gaps.size()) != n) ||
        (static_cast<int>(slips.size()) != n)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContactResolution::solve: the sizes of A, res, "
          "normals, node_dofs, gaps and slips are inconsistent");
      result.failure = "invalid problem";
      return result;
    }
    if (n == 0) {
      // no contact row: the resolution reduces to the free equilibrium
      // correction du = -A^-1 res
      ls.SetOperator(A);
      result.load.SetSize(N);
      result.load = 0.0;
      result.du.SetSize(N);
      mfem::Vector rhs(N);
      rhs = res;
      rhs *= -1.0;
      ls.Mult(rhs, result.du);
      result.driver.converged = true;
      return result;
    }
    // the rescaled rows and the gap-driven kinematic term
    const auto nd = n * d;
    mfem::SparseMatrix B_t(nd, N);
    mfem::Vector w_t(nd);
    if (!RigidBodyUnilateralContact::buildInteriorPointContactRows(
            ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t)) {
      result.failure = "invalid rows";
      return result;
    }
    // the rows are accumulated with Add: they must be finalized before the
    // condensation reads them (GetRowColumns) and the mapping back
    B_t.Finalize();
    // the dimensionless problem
    mfem::Vector diagonal;
    A.GetDiag(diagonal);
    const auto scaling =
        InteriorPointContactScaling(diagonal, B_t, res, w_t, d);
    auto scaled_A = A;
    scaled_A.ScaleRows(scaling.getFactors());
    scaled_A.ScaleColumns(scaling.getFactors());
    scaled_A *= 1 / scaling.getStiffness();
    auto scaled_res = res;
    scaling.scale(scaled_res, w_t);
    auto scaled_params = params;
    scaled_params.complementarity *= scaling.getComplementarity();
    // the linear route: the reduced condensation (the dense Schur
    // complement, the validation route) or the extended sparse coupled
    // system (the scalable route): the iteration is the same Mehrotra
    // skeleton, the linear algebra is the model's
    if (route == Route::extended) {
      const InteriorPointContactExtendedModel model(scaled_A, B_t, scaled_res,
                                                    w_t, n, d);
      result.driver = solveFromSeveralStartingPoints(
          ctx, model, n, d, tol, scaled_params, track, max_iter);
    } else {
      // the condensation factorizes the structural tangent once and reuses
      // the factorization for every right-hand side
      const auto reduced = ContactSchurReduction::reduce(ctx, ls, scaled_A, B_t,
                                                         scaled_res, w_t);
      if (!reduced.failure.empty()) {
        result.failure = reduced.failure;
        return result;
      }
      const InteriorPointContactReducedModel model(reduced.W, reduced.q, n, d);
      result.driver = solveFromSeveralStartingPoints(
          ctx, model, n, d, tol, scaled_params, track, max_iter);
      if (result.driver.converged) {
        // the displacement correction is recovered from the factorization of
        // the condensation (the solver must not be re-factorized here)
        mfem::Vector rhs(N);
        B_t.MultTranspose(result.driver.rt, rhs);
        rhs -= scaled_res;
        result.driver.du.SetSize(N);
        ls.Mult(rhs, result.driver.du);
      }
    }
    // when the Mehrotra driver stalls, the central path is followed with the
    // Asymptotic Numerical Method on the extended system, whatever the route.
    // If this continuation does not reach the solution, the failure of the
    // driver is reported below
    if (!result.driver.converged) {
      std::ignore =
          runANMFallback(ctx, scaled_A, B_t, scaled_res, w_t, n, d, tol,
                         scaled_params.complementarity, result.driver);
    }
    scaling.unscale(result.driver);
    if (!result.driver.converged) {
      result.failure = result.driver.failure.empty()
                           ? "the driver did not converge"
                           : result.driver.failure;
      return result;
    }
    mapBack(result, B_t, d, mu);
    result.stiffness = scaling.getStiffness();
    return result;
  }  // end of InteriorPointContactResolution::solve

}  // namespace mfem_mgis