/*!
 * \file   src/NewtonSolverBase.cxx
 * \brief  This file implements the `NewtonSolverBase` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <array>
#include <iomanip>
#include <memory>
#include <utility>
#include "MFEMMGIS/Parameters.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolverBase.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  NewtonSolverBase::NewtonSolverBase(
      NonLinearEvolutionProblemImplementation<true> &p)
      : NonLinearSolverBase(p) {}  // end of NewtonSolverBase

#endif /* MFEM_USE_MPI */

  NewtonSolverBase::NewtonSolverBase(
      NonLinearEvolutionProblemImplementation<false> &p)
      : NonLinearSolverBase(p) {}  // end of NewtonSolverBase

  void NewtonSolverBase::Mult(const mfem::Vector &, mfem::Vector &x) const {
    auto profiler_mult =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NSB::Mult", this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};  // fallback RAII
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    //
    this->iterations_information.clear();
    auto add_to_iterations_information = [this](Parameters &iteration,
                                                const bool ls_cv) {
      auto linear_solver_iterations =
          getNumberOfIterationsAtConvergence(this->getCorrectionLinearSolver());
      if (isValid(linear_solver_iterations)) {
        auto ls = Parameters{};
        ls.replaceOrInsert("NumberOfIterations",
                           linear_solver_iterations.value());
        ls.replaceOrInsert("HasConverged", ls_cv);
        iteration.replaceOrInsert("LinearSolver", ls);
      }
      this->iterations_information.push_back(iteration);
    };
    // log stream
    auto &log = [this]() -> std::ostream & {
      if (this->ctx_ptr == nullptr) {
        return getDefaultLogStream();
      }
      return this->ctx_ptr->log();
    }();
    // boolean stating if messages shall be displayed
    auto shall_print = [this]() -> bool {
      if (this->print_level >= 0) {
#ifdef MFEM_USE_MPI
        // We must check that a communicator has been set.
        // This is not the case in sequential computations
        if (this->GetComm() != MPI_COMM_NULL) {
          int rank = 0;
          MPI_Comm_rank(this->GetComm(), &rank);
          return rank == 0;
        }
        return true;
#else  /* MFEM_USE_MPI */
        return true;
#endif /* MFEM_USE_MPI */
      }
      if (this->ctx_ptr != nullptr) {
        return this->ctx_ptr->getVerbosityLevel() >=
               VerbosityLevel::verboseLevel3;
      }
      return false;
    }();

    mfem::Vector r;  // residual vector
    mfem::Vector c;  // opposite of the Newton's correction
    r.SetSize(this->oper->Width());
    c.SetSize(this->oper->Width());

    auto updateResidual = [this, &r, &x] {
      if (this->ctx_ptr != nullptr) {
        CatchTimeSection(*(this->ctx_ptr), "NSB::computeResidual");
        this->computeResidual(r, x);
      } else {
        this->computeResidual(r, x);
      }
      // the norm must be the same on all the processes, else the reference
      // norm, the convergence goal and the tolerances diverge: in parallel
      // computations the norm is carried by the parallel iterative solver,
      // whose inner product is reduced over the processes
      return this->Norm(r);
    };

    this->final_iter = size_type{};
    this->final_norm = std::numeric_limits<real>::max();

    if (!this->processNewUnknownsEstimate(x)) {
      this->converged = 0;
      return;
    }
    auto norm = updateResidual();
    if (!isValid(this->global_residual_reference_norm)) {
      this->global_residual_reference_norm = norm;
    }
    // the convergence criteria require an execution context. `Mult` may be
    // called without one (see `setContext`), so a fallback context is created
    // when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    if (this->ctx_ptr == nullptr) {
      fallback_ctx = std::make_unique<Context>();
    }
    // the resolution may start from the solution, e.g. when a time step is
    // solved again: the residual is then made of round-off errors, and no
    // relative precision can be reached with respect to its norm
    if (const auto minimal_norm = this->getMinimalReferenceNorm();
        *(this->global_residual_reference_norm) < minimal_norm) {
      auto& reference_ctx =
          this->ctx_ptr != nullptr ? *(this->ctx_ptr) : *(fallback_ctx);
      const auto set_norm = [&reference_ctx,
                             minimal_norm](const auto& criteria) {
        return std::all_of(criteria.begin(), criteria.end(),
                           [&reference_ctx, minimal_norm](const auto& c) {
                             return c->setGlobalResidualReferenceNorm(
                                 reference_ctx, minimal_norm);
                           });
      };
      if (!(set_norm(this->convergence_criteria) &&
            set_norm(this->additional_convergence_criteria))) {
        this->converged = 0;
        return;
      }
      this->global_residual_reference_norm = minimal_norm;
    }
    // this data member is not used, but we define it by
    // consistency
    this->initial_norm = *(this->global_residual_reference_norm);
    auto previous_norms =
        std::array<real, 2u>{this->initial_norm, this->initial_norm};

    const auto norm_goal =
        std::max(rel_tol * (*(this->global_residual_reference_norm)), abs_tol);
    auto it = size_type{};

    this->converged = 0;
    while (true) {
      auto profiler_while =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "NSB::Mult::WhileLoop",
                    this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      if (shall_print) {
        log << "Newton iteration " << std::setw(2) << it
            << " : ||r|| = " << norm << ", ||r||/||r_0|| = "
            << norm / (*(this->global_residual_reference_norm)) << '\n';
      }
      this->Monitor(it, norm, r, x);
      // the resolution fails here if the residual is not finite: a direct
      // linear solver may abort the computation if the jacobian is not finite,
      // as MUMPSSolver does
      if (!mfem::IsFinite(norm)) {
        if (this->ctx_ptr != nullptr) {
          std::ignore = this->ctx_ptr->registerErrorMessage(
              "NewtonSolverBase::Mult: the norm of the residual is not "
              "finite");
        }
        break;
      }
      //
      auto is_converged = false;
      const AbstractNonLinearSolverConvergenceCriterion::CheckArguments args{
          .r = r,
          .reference_residual_norm = *(this->global_residual_reference_norm),
          .iter = it,
          .max_iter = this->max_iter,
          .u = x};
      if (!this->convergence_criteria.empty()) {
        auto &criterion_ctx =
            this->ctx_ptr != nullptr ? *(this->ctx_ptr) : *(fallback_ctx);
        // isSatisfied must be called for each criterion, in case it
        // manipulates some values as a side effect
        is_converged = true;
        for (const auto& criterion : this->convergence_criteria) {
          const auto satisfied = criterion->isSatisfied(criterion_ctx, args);
          is_converged = is_converged && satisfied;
        }
      } else {
        // safety net: the default L2 criterion built from the tolerances of
        // the solver is created by setSolverParameters, but the solver may be
        // used without this method being called
        is_converged = norm <= norm_goal;
      }
      //
      auto &additional_criterion_ctx =
          this->ctx_ptr != nullptr ? *(this->ctx_ptr) : *(fallback_ctx);
      this->converged =
          this->processAdditionalConvergenceCriterionIsSatisfied(
              additional_criterion_ctx, is_converged, args)
              ? 1
              : 0;
      if (this->converged) {
        break;
      }
      //
      if (it >= this->max_iter) {
        break;
      }
      //
      if (!this->computeNewtonCorrection(c, r, x)) {
        auto iteration = Parameters{};
        add_to_iterations_information(iteration,
                                      false);  // Reaching this line means the
                                               // linear solver didn't converge
        break;
      }
      //
      // x_{i+1} = x_i - c * [DF(x_i)]^{-1} [F(x_i)-b]
      //      add(x, -1, c, x);
      x -= c;

      // the updated estimate may be post-processed, e.g. accelerated toward
      // the fixed point of the iteration map: the residual is then evaluated
      // at the processed estimate, which is integrated like any other one
      if (!this->postProcessUnknownsEstimate(x, c, it + 1)) {
        auto iteration = Parameters{};
        add_to_iterations_information(iteration,
                                      false);  // Reaching this line means the
                                               // updated estimate was rejected
        break;
      }

      if (!this->processNewUnknownsEstimate(x)) {
        ++it;
        // basic line-search in case of integration failure
        //
        // we keep the current direction, but reduce the amplitude by a factor
        // two until we find an estimate of the solution that do not lead
        // to an integration failure or that the number of iterations reaches
        // the maximum value
        while (true) {
          if (it >= this->max_iter) {
            break;
          }
          if (shall_print) {
            log << "Newton iteration " << std::setw(2) << it
                << ": reducing the amplitude of the correction by a "
                   "factor 2\n";
          }
          c *= real{1} / 2;
          x += c;
          if (this->processNewUnknownsEstimate(x)) {
            break;
          }
          ++it;
        }
        if (it >= this->max_iter) {
          break;
        }
      }
      updateResidual();
      previous_norms[0] = previous_norms[1];
      previous_norms[1] = norm;
      norm = this->Norm(r);
      //
      auto iteration = Parameters{};
      iteration.replaceOrInsert("Norm", norm);
      // Called after computeNewtonCorrection which uses prec->Mult
      add_to_iterations_information(
          iteration, true);  // here the linear solver did converge
      //
      ++it;
    }
    this->final_iter = it;
    this->final_norm = norm;
    if (this->converged == 1) {
      // estimation of the convergence order
      if (shall_print) {
        if ((it >= 2) && (norm > 100 * std::numeric_limits<real>::min()) &&
            (previous_norms[0] > 100 * std::numeric_limits<real>::min()) &&
            (previous_norms[1] > 100 * std::numeric_limits<real>::min())) {
          const auto e1 = std::log(norm / previous_norms[1]);
          const auto e2 = std::log(previous_norms[1] / previous_norms[0]);
          if (std::abs(e2) > 100 * std::numeric_limits<real>::min()) {
            log << "Convergence order " << e1 / e2 << "\n\n";
          } else {
            log << "Convergence order undefined\n\n";
          }
        } else {
          log << "Convergence order undefined\n\n";
        }
      }
    }
  }  // end of Mult

  bool NewtonSolverBase::computeNewtonCorrection(
      mfem::Vector &c,
      const mfem::Vector &r,
      const mfem::Vector &u) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NSB::computeNewtonCorrection",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    this->prec->SetOperator(this->getJacobian(u));
    {
      auto profiler_mfem =
          this->ctx_ptr != nullptr
              ? this->ctx_ptr->startNewProfiling(
                    "MFEM::Mult(r,c)", this->ctx_ptr->isProfilingEnabled())
              : mgis::ProfilingSection{};
      this->prec->Mult(r, c);  // c = [DF(x_i)]^{-1} [F(x_i)-b]
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(*(this->prec));
  }  // end of computeNewtonCorrection

  LinearSolver &NewtonSolverBase::getCorrectionLinearSolver() const noexcept {
    return *(this->prec);
  }  // end of getCorrectionLinearSolver

  real NewtonSolverBase::getMinimalReferenceNorm() const noexcept {
    return real{};
  }  // end of getMinimalReferenceNorm

  bool NewtonSolverBase::postProcessUnknownsEstimate(
      mfem::Vector &, const mfem::Vector &, size_type) const noexcept {
    return true;
  }  // end of postProcessUnknownsEstimate

  NewtonSolverBase::~NewtonSolverBase() = default;

}  // end of namespace mfem_mgis
