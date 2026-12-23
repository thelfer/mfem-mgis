/*!
 * \file   src/NonLinearEvolutionProblemImplementation.cxx
 * \brief  This file implements the `NonLinearEvolutionProblemImplementation`
 * class
 * \author Thomas Helfer
 * \date   11/12/2020
 */

#include <algorithm>
#include "mfem/fem/datacollection.hpp"

#include <map>
#include <memory>
#include <set>
#include <vector>
#include <mfem/linalg/constraints.hpp>

#ifdef MFEM_USE_PETSC
#include "mfem/linalg/petsc.hpp"
#endif /* MFEM_USE_PETSC */
#include "mfem/linalg/sparsemat.hpp"
#include "mfem/fem/linearform.hpp"
#include "mfem/fem/bilinearform.hpp"
#include "mfem/fem/bilininteg.hpp"
#include "mfem/fem/lininteg.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/plinearform.hpp"
#include "mfem/fem/pbilinearform.hpp"
#endif /* MFEM_USE_MPI */

#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/PostProcessingFactory.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MultiMaterialNonLinearIntegrator.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverFactory.hxx"
#include "MFEMMGIS/PostProcessing/NonLinearEvolutionProblemPostProcessingBase.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"

namespace mfem_mgis {

  // template <bool parallel>
  // static void export_prediction(
  //     mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& p,
  //     mfem_mgis::GridFunction<parallel>& mdu,
  //     const real te) {
  //   static auto cycle = size_type{1};
  //   auto& fed = p.getFiniteElementDiscretization();
  //   auto exporter = mfem::ParaViewDataCollection{
  //       parallel ? "result-prediction-test-parallel"
  //                : "result-prediction-test"};
  //   exporter.SetMesh(&(fed.template getMesh<parallel>()));
  //   exporter.SetDataFormat(mfem::VTKFormat::BINARY);
  //   exporter.RegisterField("OppositeOfDisplacementIncrementPrediction",
  //   &mdu); exporter.SetCycle(cycle); exporter.SetTime(te); exporter.Save();
  //   ++cycle;
  // }

  template <bool parallel>
  struct PredictionResult {
    //! \brief prediction of the opposite of the increment of the unknowns
    std::unique_ptr<mfem_mgis::GridFunction<parallel>> mdu;
    //! \brief norm of the initial residual
    const real initial_residual_norm;
  };

  [[nodiscard]] static IntegrationType convertToIntegrationType(
      const PredictionOperator o) noexcept {
    if (o == PredictionOperator::ELASTIC) {
      return IntegrationType::PREDICTION_ELASTIC_OPERATOR;
    } else if (o == PredictionOperator::SECANT) {
      return IntegrationType::PREDICTION_SECANT_OPERATOR;
    } else if (o == PredictionOperator::TANGENT) {
      return IntegrationType::PREDICTION_TANGENT_OPERATOR;
    }
    abort(
        "convertToIntegrationType: internal error, "
        "unsupported prediction operator");
  }  // end of convertToIntegrationType

  [[nodiscard]] static IntegrationType convertToIntegrationType(
      const IntegrationOperator o) noexcept {
    if (o == IntegrationOperator::ELASTIC) {
      return IntegrationType::INTEGRATION_ELASTIC_OPERATOR;
    } else if (o == IntegrationOperator::SECANT) {
      return IntegrationType::INTEGRATION_SECANT_OPERATOR;
    } else if (o == IntegrationOperator::TANGENT) {
      return IntegrationType::INTEGRATION_TANGENT_OPERATOR;
    } else if (o == IntegrationOperator::CONSISTENT_TANGENT) {
      return IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR;
    }
    abort(
        "convertToIntegrationType: internal error, "
        "unsupported integration operator");
  }  // end of convertToIntegrationType

  template <bool parallel>
  [[nodiscard]] std::optional<PredictionResult<parallel>> computePrediction(
      mfem_mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& p,
      LinearSolver& ls,
      const real t,
      const real dt,
      const bool discardLinearSolverFailure) noexcept {
    auto fed = p.getFiniteElementDiscretization();
    auto& fespace = fed.template getFiniteElementSpace<parallel>();
    const auto& u0 = p.getUnknowns(mfem_mgis::bts);
    auto success = [&p, &u0, dt] {
      const auto policy = p.getPredictionPolicy();
      if (policy.strategy ==
          PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION) {
        if (policy.prediction_operator ==
            PredictionOperator::LAST_ITERATE_OPERATOR) {
          if (p.areStiffnessOperatorsFromLastIterationAvailable()) {
            return true;
          }
          return p.integrate(
              u0, convertToIntegrationType(PredictionOperator::ELASTIC), {});
        } else {
          return p.integrate(
              u0, convertToIntegrationType(policy.prediction_operator), {});
        }
      }
      const auto ndt = [&policy, dt] {
        if (policy.null_time_increment) {
          return real{};
        }
        return dt;
      }();
      return p.integrate(
          u0, convertToIntegrationType(policy.integration_operator), ndt);
    }();
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      success = isTrueOnAllProcesses(fed, success);
    }
#endif /* MFEM_USE_MPI */
    if (!success) {
      return ctx.registerErrorMessage("integration failure");
    }
    //
    auto u0_local = mfem_mgis::GridFunction<parallel>(&fespace);
    if constexpr (parallel) {
      u0_local.Distribute(u0);
    } else {
      u0_local = u0;
    }
    auto operators = p.getLinearizedOperators(ctx, u0_local);
    if (isInvalid(operators)) {
      return {};
    }
    //
    auto mdu = std::make_unique<mfem_mgis::GridFunction<parallel>>(&fespace);
    *mdu = 0.0;
    auto a = mfem_mgis::BilinearForm<parallel>(&fespace);
    a.AddDomainIntegrator(operators->K.release());
    auto b = mfem_mgis::LinearForm<parallel>(&fespace);
    if (operators->mFi.get() != nullptr) {
      b.AddDomainIntegrator(operators->mFi.release());
    }
    //
    for (const auto& bc : p.getBoundaryConditions()) {
      if (!bc->addLinearFormIntegrators(ctx, a, b, u0_local, t, dt)) {
        return {};
      }
    }
    //
    a.Assemble();
    b.Assemble();
    //
    auto A = [] {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return mfem::HypreParMatrix{};
      } else {
        return mfem::SparseMatrix{};
      }
#else
      return mfem::SparseMatrix{};
#endif /* MFEM_USE_MPI */
    }();
    mfem::Vector B, X;
    //
    auto essential_dofs = p.getEssentialDegreesOfFreedom();
    auto edofs_list = mfem::Array<mfem_mgis::size_type>(essential_dofs.data(),
                                                        essential_dofs.size());
    auto mdu_values = mfem::Vector(fespace.GetTrueVSize());
    mdu_values = 0.0;
    // a boundary condition may fail on some processes only, e.g. if its
    // degrees of freedom are handled by one process
    const auto& dirichlet_bcs = p.getDirichletBoundaryConditions();
    const auto increments_success = std::all_of(
        dirichlet_bcs.begin(), dirichlet_bcs.end(),
        [&ctx, &mdu_values, t, dt](const auto& bc) {
          // we impose the opposite of the displacement increment
          return bc->setImposedValuesIncrements(ctx, mdu_values, t, t + dt, -1);
        });
    if (!isTrueOnAllProcesses(fed, increments_success)) {
      return {};
    }
    if constexpr (parallel) {
      mdu->Distribute(mdu_values);
    } else {
      mdu->SetFromTrueDofs(mdu_values);
    }
    //
    a.FormLinearSystem(edofs_list, *mdu, b, A, X, B);
    const auto& constraints = p.getConstraints();
    if (constraints.empty()) {
      // the essential degrees of freedom are excluded from the norm: the
      // residual of the non linear solver is null for them, and their values
      // in B depend on the diagonal policy (the diagonal of the stiffness in
      // sequential, one in parallel)
      const auto norm = [&B, &fespace, &essential_dofs] {
        auto r = B;
        for (const auto i : essential_dofs) {
          r[i] = real{0};
        }
        if constexpr (parallel) {
          return std::sqrt(mfem::InnerProduct(fespace.GetComm(), r, r));
        } else {
          return std::sqrt(mfem::InnerProduct(r, r));
        }
      }();
      ls.SetOperator(A);
      ls.Mult(B, X);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(ls))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
      // an iterative linear solver only approximates the imposed increments,
      // which are known exactly
      for (const auto i : essential_dofs) {
        X[i] = mdu_values[i];
      }
      a.RecoverFEMSolution(X, b, *mdu);
      //
      return PredictionResult<parallel>{.mdu = std::move(mdu),
                                        .initial_residual_norm = norm};
    }
    //
    // === the multi-point constraints are enforced through the shared
    // enforcement mechanism, with the strategies of the constraints ===
    // the constraints enforced by elimination are eliminated, as in the
    // nonlinear solver, and the constraints enforced by Lagrange multipliers
    // enter the coupled KKT system of the prediction, so that the prediction
    // is reaction-aware for them too; the prediction of the multipliers
    // warm starts the next resolution
    auto& enforcement = p.getConstraintEnforcement();
    const auto& fed_pred = p.getFiniteElementDiscretization();
    auto built = enforcement.build(ctx, constraints, fed_pred,
                                   p.getEssentialDegreesOfFreedom(), parallel);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the status must be the same on all the processes
      built = isTrueOnAllProcesses(fed_pred, built);
    }
#endif /* MFEM_USE_MPI */
    if (!built) {
      return {};
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the ties between the processes, if any, are part of the elimination
      // operator `P`; the prolongation is built before the particular
      // solution, whose multiplier action, and before the reference norm,
      // which is the norm of the projected residual
      enforcement.prepareProjector(A);
      const auto pred_comm =
          fed_pred.template getFiniteElementSpace<true>().GetComm();
      if (!enforcement.buildProlongation(ctx, fed_pred, pred_comm)) {
        return {};
      }
    }
#endif /* MFEM_USE_MPI */
    // the linear solver selected by the LinearSolver method parameter of the
    // constraints, when present, the linear solver of the problem otherwise
    auto& cls = enforcement.getLinearSolver(ls);
    // particular solution `g` of `C g = d(t + dt) - C u_0`, where the
    // right-hand side of each constraint is the increment of its imposed
    // value
    const mfem::Vector& u0_true = u0_local.GetTrueVector();
    const auto N_true = u0_true.Size();
    // u_0 in the global true dof numbering, required by the global rows of
    // the constraints whose columns span several processes: in parallel
    // computations, the local true vectors are gathered
    const mfem::Vector* u0_global = &u0_true;
#ifdef MFEM_USE_MPI
    auto u0_glob = mfem::Vector{};
    if constexpr (parallel) {
      // the global true dof numbering is the prefix sum of the local true
      // sizes in process order, as the true dof offsets of the finite element
      // space and the global columns of the constraint rows: the local true
      // vectors are gathered
      const auto ltdof = u0_true.Size();
      const auto nranks = getMPISize(fespace.GetComm());
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    fespace.GetComm());
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto p = 0; p != nranks; ++p) {
        displs[p] = total;
        total += counts[p];
      }
      u0_glob.SetSize(total);
      MPI_Allgatherv(u0_true.GetData(), ltdof,
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
                     u0_glob.GetData(), counts.data(), displs.data(),
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
                     fespace.GetComm());
      u0_global = &u0_glob;
    }
#endif /* MFEM_USE_MPI */
    std::vector<mfem::Vector> dd(constraints.size());
    std::vector<const mfem::Vector*> rhs(constraints.size());
    for (std::size_t k = 0; k != constraints.size(); ++k) {
      const auto& Bc = constraints[k]->getConstraintMatrix();
      dd[k].SetSize(Bc.Height());
      Bc.Mult(u0_true, dd[k]);
      const auto& d1 = constraints[k]->getConstraintRHS();
      for (int r = 0; r != Bc.Height(); ++r) {
        dd[k][r] = d1[r] - dd[k][r];
      }
      rhs[k] = &dd[k];
    }
    // right-hand side of the global rows: the increment of the imposed value
    // with respect to the current solution, as for the local rows
    std::vector<mfem::Vector> ddg(constraints.size());
    std::vector<const mfem::Vector*> global_rhs(constraints.size());
    for (std::size_t k = 0; k != constraints.size(); ++k) {
      const auto* const G = constraints[k]->getGlobalRows();
      if (G == nullptr) {
        continue;
      }
      ddg[k].SetSize(G->Height());
      G->Mult(*u0_global, ddg[k]);
      const auto& dg1 = constraints[k]->getGlobalRowsRHS();
      for (int r = 0; r != G->Height(); ++r) {
        ddg[k][r] = dg1[r] - ddg[k][r];
      }
      global_rhs[k] = &ddg[k];
    }
    auto g = mfem::Vector(N_true);
    enforcement.particularSolution(rhs, global_rhs, g);
    // right-hand side of the reduced prediction system: the residual of the
    // problem at u_0, for the loads at the end of the time step, is B, and
    // the prediction is a constrained Newton step: the projected residual at
    // the predicted unknowns u_0 + g + T du_p is T^T (B + A g) + T^T A T du_p,
    // hence the reduced right-hand side is w = -(B + A g). NOTE: B vanishes
    // in the directions projected out by T^T when the problem is loaded only
    // by the constraints, so that this right-hand side does not distinguish
    // the sign conventions of the loaded and of the constraint-driven
    // problems; the FractureSurfaceTest checks the loaded case.
    mfem::Vector w(B.Size());
    w = B;
    {
      auto Ag = mfem::Vector(N_true);
      A.Mult(g, Ag);
      w += Ag;
    }
    const auto R = enforcement.multiplier_matrix.Height();
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the branch must be the same on all the processes, else the reduction
      // would not be synchronized: a process may own no multiplier row even
      // though another process does
      auto has_multipliers = R != 0;
      has_multipliers = isTrueOnAnyProcess(fespace.GetComm(), has_multipliers);
      if (has_multipliers) {
        // same characteristic stiffness as
        // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
        // reference norm must weigh the multiplier constraints with the
        // stiffness of their own degrees of freedom. The jacobian of the
        // problem is a hypre parallel matrix: the largest diagonal term owned
        // by the process is merged with a maximum reduction, so that the
        // characteristic stiffness is the same on all the processes
        auto diagonal = mfem::Vector{};
        A.GetDiag(diagonal);
        auto k = diagonal.Normlinf();
        MPI_Allreduce(MPI_IN_PLACE, &k, 1, mpi_type<real>, MPI_MAX,
                      fespace.GetComm());
        k = k > 0 ? k : real{1};
        enforcement.multiplier_row_stiffnesses.SetSize(R);
        for (int row = 0; row != R; ++row) {
          enforcement.multiplier_row_stiffnesses[row] = k;
        }
      }
    } else
#endif /* MFEM_USE_MPI */
    if ((R != 0) && (enforcement.multiplier_row_stiffnesses.Size() == 0)) {
      // same characteristic stiffness as
      // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
      // reference norm must weigh the multiplier constraints with the
      // stiffness of their own degrees of freedom
      auto diagonal = mfem::Vector{};
      A.GetDiag(diagonal);
      enforcement.multiplier_row_stiffnesses.SetSize(R);
      for (int row = 0; row != R; ++row) {
        auto k = real{};
        for (int j = 0; j != enforcement.multiplier_matrix.RowSize(row);
             ++j) {
          k = std::max(k, std::abs(diagonal[enforcement.multiplier_matrix
                                              .GetRowColumns(row)[j]]));
        }
        enforcement.multiplier_row_stiffnesses[row] = k > 0 ? k : real{1};
      }
    }
    // the reference norm is the one of the residual of the constrained Newton
    // solver at u_0 + g, i.e. the projection of B + A g, which excludes the
    // reactions of the constraints enforced by elimination, completed by the
    // contribution M^T (lambda - W d~) of the constraints enforced by
    // Lagrange multipliers, where lambda are the multipliers before the
    // prediction and W the weights of the multiplier rows used by the non
    // linear solver, see `ConstrainedNewtonSolver::computeResidual`
    const auto norm = [&w, &fespace, &essential_dofs, &enforcement, R] {
      auto r = w;
      mfem::Vector v;
      if (R != 0) {
        v = enforcement.multipliers;
        for (int row = 0; row != R; ++row) {
          v[row] -= enforcement.getMultiplierRowWeight(row) *
                    enforcement.lifted_multiplier_rhs[row];
        }
      }
      // the product is carried by the parallel multiplier matrix when some
      // row has remote columns, see multiplierTransposeAction and issue
      // #572. It is called unconditionally in parallel computations, as it
      // is collective in that case, even on a process owning no multiplier
      // row
      enforcement.multiplierTransposeAction(v, r);
      auto r_p =
          mfem::Vector(parallel ? r.Size() : enforcement.primaryDofs().Size());
      enforcement.projectTranspose(r, r_p);
      if constexpr (parallel) {
        for (const auto i : essential_dofs) {
          r_p[i] = real{0};
        }
        return std::sqrt(mfem::InnerProduct(fespace.GetComm(), r_p, r_p));
      } else {
        return std::sqrt(mfem::InnerProduct(r_p, r_p));
      }
    }();
    w *= real{-1};
    // the branch must be the same on all the processes, else the collective
    // calls of the two branches would not be synchronized: a process may own
    // no multiplier row even though another process does, e.g. when the rows
    // of a constraint are distributed over the processes and a process owns
    // no row of any constraint enforced by Lagrange multipliers
    auto has_multipliers = R != 0;
    if constexpr (parallel) {
      has_multipliers = isTrueOnAnyProcess(fespace.GetComm(), has_multipliers);
    }
    if (!has_multipliers) {
      // no multiplier constraint: the prediction is the solution of the
      // reduced system
      if constexpr (parallel) {
        auto w_red = mfem::Vector(N_true);
        enforcement.projectTranspose(w, w_red);
        cls.SetOperator(*enforcement.reducedJacobianParallel(A));
        auto du_p = mfem::Vector(N_true);
        cls.Mult(w_red, du_p);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(cls))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the increment of the unknowns is g + P du_p, and `mdu` is its
        // opposite, as the solution at the end of the time step is
        // u_0 - mdu
        enforcement.lift(du_p, X);
        X += g;
        X *= real{-1};
      } else {
        auto w_red = mfem::Vector(enforcement.primaryDofs().Size());
        enforcement.projectTranspose(w, w_red);
        cls.SetOperator(*enforcement.reducedJacobian(A));
        auto du_p = mfem::Vector(enforcement.primaryDofs().Size());
        cls.Mult(w_red, du_p);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(cls))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the increment of the unknowns is g + T du_p, and `mdu` is its
        // opposite, as the solution at the end of the time step is
        // u_0 - mdu
        enforcement.lift(du_p, X);
        X += g;
        X *= real{-1};
      }
    } else {
      // multiplier constraints: the coupled KKT system is solved. In parallel
      // computations, the multiplier unknowns are interleaved with the
      // degrees of freedom of the process owning their constraint rows, see
      // ConstraintEnforcement::assembleCoupledSystemParallel
      if constexpr (parallel) {
        enforcement.prepareProjector(A);
        auto* J_red = enforcement.reducedJacobianParallel(A);
        mfem::Vector b_coupled;
        // the first block right-hand side follows from the stationarity of
        // the prediction system at the predicted unknowns, as in the
        // sequential case: the residual of the problem at u_0 is B, the
        // residual of the prediction system at u_0 + g + P du_p is
        // B + A (g + P du_p), whose projection is P^T (B + A g) + P^T A P du_p
        auto r_p = mfem::Vector(N_true);
        enforcement.projectTranspose(w, r_p);
        r_p *= real{-1};
        // the multiplier right-hand side is the lifted right-hand side `d~`:
        // the particular solution is passed as the current estimate of the
        // unknowns, so that `d_M - M u` reduces to `d~`
        auto* K = enforcement.assembleCoupledSystemParallel(*J_red, r_p, g,
                                                            b_coupled);
        ls.SetOperator(*K);
        auto x_coupled = mfem::Vector(N_true + R);
        ls.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(ls))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the predicted Lagrange multipliers warm start the next resolution:
        // the multiplier block of the coupled system is the increment of the
        // multipliers with respect to the lifted right-hand side `d~`, see
        // the documentation of `assembleCoupledSystemParallel`
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] =
              x_coupled[N_true + row] + enforcement.lifted_multiplier_rhs[row];
        }
        // the increment of the unknowns is g + P du_p, and `mdu` is its
        // opposite, as the solution at the end of the time step is
        // u_0 - mdu
        auto du_p = mfem::Vector(N_true);
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
        enforcement.lift(du_p, X);
        X += g;
        X *= real{-1};
      } else {
        auto* J_red = enforcement.reducedJacobian(A);
        mfem::SparseMatrix A_coupled;
        mfem::Vector b_coupled;
        // the prediction solves the coupled KKT system
        //   [[T^T A T + B^T B, B^T], [B, 0]] [du_p; x_lambda]
        //     = [T^T w; d~],
        // where w = -(B + A g) is the reduced right-hand side and
        // d~ = lifted_multiplier_rhs is the lifted right-hand side of the
        // multiplier constraints. The right-hand side passed to the
        // enforcement being the increment of the imposed values, the primary
        // part of the current solution must not be subtracted from the
        // multiplier right-hand side: a null solution is passed. The first
        // block right-hand side follows from the stationarity of the
        // prediction system at the predicted unknowns: the residual of the
        // problem at u_0 is B, the residual of the prediction system at
        // u_0 + g + T du_p is B + A (g + T du_p), whose projection is
        // T^T (B + A g) + T^T A T du_p, and the multiplier contribution
        // B^T x_lambda + B^T d~ completes the KKT system.
        auto r_p = mfem::Vector(enforcement.primaryDofs().Size());
        enforcement.projectTranspose(w, r_p);
        r_p *= real{-1};
        auto u_null = mfem::Vector(N_true);
        u_null = 0.0;
        enforcement.assembleCoupledSystem(*J_red, r_p, u_null, A_coupled,
                                          b_coupled);
        cls.SetOperator(A_coupled);
        auto x_coupled = mfem::Vector(enforcement.primaryDofs().Size() + R);
        cls.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(cls))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the predicted Lagrange multipliers warm start the next resolution:
        // the multiplier block of the coupled system is the increment of the
        // multipliers with respect to the lifted right-hand side `d~`, see
        // the documentation of `assembleCoupledSystem`
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] =
              x_coupled[enforcement.primaryDofs().Size() + row] +
              enforcement.lifted_multiplier_rhs[row];
        }
        // the increment of the unknowns is g + T du_p, and `mdu` is its
        // opposite, as the solution at the end of the time step is
        // u_0 - mdu
        auto du_p = mfem::Vector(enforcement.primaryDofs().Size());
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
        enforcement.lift(du_p, X);
        X += g;
        X *= real{-1};
      }
    }
    // an iterative linear solver only approximates the imposed increments,
    // which are known exactly
    for (const auto i : essential_dofs) {
      X[i] = mdu_values[i];
    }
    a.RecoverFEMSolution(X, b, *mdu);
    return PredictionResult<parallel>{.mdu = std::move(mdu),
                                      .initial_residual_norm = norm};
  }  // end of computePrediction

  /*!
   * \brief post-processing defined by an std::function
   * \tparam parallel: boolean stating if the computations are performed in
   * parallel.
   */
  template <bool parallel>
  struct StdFunctionPostProcessing final
      : NonLinearEvolutionProblemPostProcessingBase<parallel> {
    /*!
     * \brief constructor
     * \param[in] fct: function executing the postprocessing
     */
    StdFunctionPostProcessing(
        const std::function<void(const real, const real)>& fct)
        : f(fct) {
      if (!f) {
        raise("invalid function");
      }
    }  // end of StdFunctionPostProcessing
    //
    [[nodiscard]] bool execute(
        Context& ctx,
        NonLinearEvolutionProblemImplementation<parallel>& p,
        const real t,
        const real dt) noexcept override {
      auto success = true;
      auto fed = p.getFiniteElementDiscretization();
      try {
        this->f(t, dt);
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(ctx);
        success = false;
      }
      return isTrueOnAllProcesses(fed, success);
    }  // end of execute
    //! \brief destructor
    ~StdFunctionPostProcessing() override = default;

   private:
    //! \brief function executing the post-processing
    std::function<void(const real, const real)> f;
  };  // end of struct StdFunctionPostProcessing

#ifdef MFEM_USE_MPI

  NonLinearEvolutionProblemImplementation<true>::
      NonLinearEvolutionProblemImplementation(Context& ctx,
                                              FiniteElementDiscretization fed,
                                              const Hypothesis h,
                                              const Parameters& p)
      : NonLinearEvolutionProblemImplementationBase(
            ctx,
            fed,
            h,
            extract(throwing,
                    p,
                    NonLinearEvolutionProblemImplementationBase::
                        getParametersList())),
        mfem::ParNonlinearForm(&(fed.getFiniteElementSpace<true>())) {
    //
    auto or_raise = ctx.getThrowingFailureHandler();
    auto validator = ParametersValidator{}.add(
        NonLinearEvolutionProblemImplementationBase::getParametersList());
    validator.validate(ctx, p) | or_raise;
    //
    if (this->fe_discretization.getMesh<true>().Dimension() !=
        mgis::behaviour::getSpaceDimension(h)) {
      raise(
          "NonLinearEvolutionProblemImplementationBase::"
          "NonLinearEvolutionProblemImplementationBase: "
          "modelling hypothesis is not consistent with the spatial dimension "
          "of the mesh");
    }
    auto set_solver = [&ctx, this, &p, &or_raise] {
      if (mfem_mgis::contains(
              p,
              NonLinearEvolutionProblemImplementationBase::NonLinearSolver)) {
        const auto [n, params] = extractFactoryArgument(
            throwing,
            mfem_mgis::get<Parameters>(
                throwing, p,
                NonLinearEvolutionProblemImplementationBase::NonLinearSolver));
        auto& f = NonLinearSolverFactory::get();
        this->solver = f.generate(ctx, n, *this, params) | or_raise;
      } else {
        this->solver = std::make_unique<NewtonSolver>(*this);
      }
    };
#ifdef MFEM_USE_PETSC
    if (usePETSc()) {
      this->petsc_solver = std::make_unique<mfem::PetscNonlinearSolver>(
          this->getFiniteElementSpace().GetComm(), *this);
      this->petsc_solver->iterative_mode = true;
    } else {
      set_solver();
    }
#else  /* MFEM_USE_PETSC */
    set_solver();
#endif /* MFEM_USE_PETSC */
    if (this->mgis_integrator != nullptr) {
      this->AddDomainIntegrator(this->mgis_integrator);
    }
  }  // end of NonLinearEvolutionProblemImplementation

  std::optional<real>
  NonLinearEvolutionProblemImplementation<true>::computePrediction(
      Context& ctx, const real t, const real dt) noexcept {
#ifdef MFEM_USE_PETSC
    // the prediction requires a linear solver, which cannot be set when PETSc
    // is used, so the prediction is not supported in that mode
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "prediction is not supported when PETSc is used");
    }
#endif /* MFEM_USE_PETSC */
    if (this->linear_solver.get() == nullptr) {
      return ctx.registerErrorMessage("linear solver not initialized");
    }
    const auto discardLinearSolverFailure = [this] {
      if (this->solver.get() != nullptr) {
        return this->solver->isLinearSolverFailureDiscarded();
      }
      return false;
    }();
    const auto oresult = ::mfem_mgis::computePrediction<true>(
        ctx, *this, *(this->linear_solver), t, dt, discardLinearSolverFailure);
    // defensive test: `this->solver` is null when PETSc is used (see the
    // constructor), although the prediction is rejected earlier in that case
    if (this->solver.get() != nullptr) {
      this->solver->setLinearSolver(*(this->linear_solver));
    }
    if (isInvalid(oresult)) {
      return {};
    }
    this->u1 = this->u0;
    this->u1 -= oresult->mdu->GetTrueVector();
    return oresult->initial_residual_norm;
  }  // end of computePrediction

  void NonLinearEvolutionProblemImplementation<true>::Mult(
      const mfem::Vector& u, mfem::Vector& r) const {
    return mfem_mgis::NonlinearForm<true>::Mult(u, r);
  }  // end of Mult

  bool NonLinearEvolutionProblemImplementation<true>::addBoundaryCondition(
      Context& ctx,
      std::unique_ptr<AbstractDirichletBoundaryCondition> bc) noexcept {
    if (bc.get() == nullptr) {
      return ctx.registerErrorMessage("invalid boundary condition");
    }
    // a boundary condition bound to a problem shall not be added to another
    // problem
    if (const auto* m = bc->getLoadingEvolutionManager();
        (m != nullptr) && (m != &this->getLoadingEvolutionManager())) {
      return ctx.registerErrorMessage(
          "the boundary condition references another nonlinear evolution "
          "problem");
    }
    // the degrees of freedom must not be involved in a multi-point constraint.
    // They may be handled by another essential boundary condition, e.g. at the
    // corner of two adjacent boundaries
    if (!this->checkDofsAreNotShared(ctx, bc->getHandledDegreesOfFreedom(),
                                     nullptr)) {
      return false;
    }
    this->dirichlet_boundary_conditions.push_back(std::move(bc));
    return true;
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementation<true>::addBoundaryCondition(
      Context& ctx, std::unique_ptr<AbstractBoundaryCondition> f) noexcept {
    if (f.get() == nullptr) {
      return ctx.registerErrorMessage("invalid boundary condition");
    }
    // a boundary condition bound to a problem shall not be added to another
    // problem
    if (const auto* m = f->getLoadingEvolutionManager();
        (m != nullptr) && (m != &this->getLoadingEvolutionManager())) {
      return ctx.registerErrorMessage(
          "the boundary condition references another nonlinear evolution "
          "problem");
    }
    if (!f->addNonlinearFormIntegrator(ctx, *this, this->u1)) {
      return false;
    }
    this->boundary_conditions.push_back(std::move(f));
    return true;
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementation<true>::addPostProcessing(
      Context& ctx,
      std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<true>>
          p) noexcept {
    if (p.get() == nullptr) {
      return ctx.registerErrorMessage("invalid post-processing");
    }
    this->postprocessings.push_back(std::move(p));
    return true;
  }  // end of addPostProcessing

  bool NonLinearEvolutionProblemImplementation<true>::addPostProcessing(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = PostProcessingFactory<true>::getFactory();
    return this->addPostProcessing(ctx, f.generate(ctx, n, *this, p));
  }  // end of addPostProcessing

  bool NonLinearEvolutionProblemImplementation<true>::setLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    if (isInvalid(s)) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->updateLinearSolver(ctx, std::move(s));
    return true;
  }

  bool NonLinearEvolutionProblemImplementation<true>::setLinearSolver(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = LinearSolverFactory<true>::getFactory();
    auto& fespace = this->getFiniteElementSpace();
    auto s = f.generate(ctx, n, fespace, p);
    if (isInvalid(s)) {
      return false;
    }
    this->updateLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setLinearSolver

  bool
  NonLinearEvolutionProblemImplementation<true>::setEliminationLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    if (isInvalid(s)) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->updateEliminationLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setEliminationLinearSolver

  bool
  NonLinearEvolutionProblemImplementation<true>::setEliminationLinearSolver(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = LinearSolverFactory<true>::getFactory();
    auto& fespace = this->getFiniteElementSpace();
    auto s = f.generate(ctx, n, fespace, p);
    if (isInvalid(s)) {
      return false;
    }
    this->updateEliminationLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setEliminationLinearSolver

  bool NonLinearEvolutionProblemImplementation<true>::addPostProcessing(
      Context& ctx,
      const std::function<void(const real, const real)>& p) noexcept {
    if (!p) {
      return ctx.registerErrorMessage("invalid post-processing function");
    }
    auto ptr = make_unique<StdFunctionPostProcessing<true>>(ctx, p);
    if (isInvalid(ptr)) {
      return false;
    }
    return this->addPostProcessing(ctx, std::move(ptr));
  }  // end of addPostProcessing

  bool
  NonLinearEvolutionProblemImplementation<true>::executeInitialPostProcessings(
      Context& ctx, const real t) noexcept {
    for (auto& p : this->postprocessings) {
      if (!p->hasExecuteInitialPostProcessingAlreadyBeenCalled()) {
        if (!p->executeInitialPostProcessing(ctx, *this, t)) {
          return false;
        }
      }
    }
    return true;
  }  // end of executeInitialPostProcessings

  bool NonLinearEvolutionProblemImplementation<true>::executePostProcessings(
      Context& ctx, const real t, const real dt) noexcept {
    auto success = true;
    for (auto& p : this->postprocessings) {
      if (!p->execute(ctx, *this, t, dt)) {
        success = false;
      }
    }
    return success;
  }  // end of executePostProcessings

  Mesh<true>& NonLinearEvolutionProblemImplementation<true>::getMesh() {
    return this->fe_discretization.getMesh<true>();
  }  // end of getMesh

  const Mesh<true>& NonLinearEvolutionProblemImplementation<true>::getMesh()
      const {
    return this->fe_discretization.getMesh<true>();
  }  // end of getMesh

  FiniteElementSpace<true>&
  NonLinearEvolutionProblemImplementation<true>::getFiniteElementSpace() {
    return this->fe_discretization.getFiniteElementSpace<true>();
  }  // end of getFiniteElementSpace

  const FiniteElementSpace<true>&
  NonLinearEvolutionProblemImplementation<true>::getFiniteElementSpace() const {
    return this->fe_discretization.getFiniteElementSpace<true>();
  }  // end of getFiniteElementSpace

  bool NonLinearEvolutionProblemImplementation<true>::integrate(
      const mfem::Vector& u,
      const IntegrationType it,
      const std::optional<real> odt) {
    if (this->mgis_integrator == nullptr) {
      return true;
    }
    const auto dt = this->mgis_integrator->getTimeIncrement();
    if (odt.has_value()) {
      this->mgis_integrator->setTimeIncrement(*odt);
    }
    const auto& pu = this->Prolongate(u);
    const auto& fespace = this->getFiniteElementSpace();
    mfem::Array<int> vdofs;
    mfem::Vector ue;
    bool success = true;
    for (size_type i = 0; success && (i != fespace.GetNE()); ++i) {
      const auto& e = *(fespace.GetFE(i));
      auto& tr = *(fespace.GetElementTransformation(i));
      fespace.GetElementVDofs(i, vdofs);
      pu.GetSubVector(vdofs, ue);
      success = this->mgis_integrator->integrate(e, tr, ue, it);
    }
    success = isTrueOnAllProcesses(this->fe_discretization, success);
    if ((success) && (it != IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR)) {
      this->hasStiffnessOperatorsBeenComputed = true;
    }
    this->mgis_integrator->setTimeIncrement(dt);
    return success;
  }  // end of integrate

  void NonLinearEvolutionProblemImplementation<true>::
      markDegreesOfFreedomHandledByDirichletBoundaryConditions(
          std::vector<size_type> dofs) {
    auto tmp = mfem::Array<size_type>(dofs.data(), dofs.size());
    this->SetEssentialTrueDofs(tmp);
  }  // end of markDegreesOfFreedomHandledByDirichletBoundaryConditions

  NonLinearEvolutionProblemImplementation<
      true>::~NonLinearEvolutionProblemImplementation() = default;

#endif /* MFEM_USE_MPI */

  NonLinearEvolutionProblemImplementation<false>::
      NonLinearEvolutionProblemImplementation(Context& ctx,
                                              FiniteElementDiscretization fed,
                                              const Hypothesis h,
                                              const Parameters& p)
      : NonLinearEvolutionProblemImplementationBase(
            ctx,
            fed,
            h,
            extract(throwing,
                    p,
                    NonLinearEvolutionProblemImplementationBase::
                        getParametersList())),
        mfem::NonlinearForm(&(fed.getFiniteElementSpace<false>())) {
    //
    auto or_raise = ctx.getThrowingFailureHandler();
    auto validator = ParametersValidator{}.add(
        NonLinearEvolutionProblemImplementationBase::getParametersList());
    validator.validate(ctx, p) | or_raise;
    //
    if (this->fe_discretization.getMesh<false>().Dimension() !=
        mgis::behaviour::getSpaceDimension(h)) {
      raise(
          "NonLinearEvolutionProblemImplementationBase::"
          "NonLinearEvolutionProblemImplementationBase: "
          "modelling hypothesis is not consistent with the spatial dimension "
          "of the mesh");
    }
    if (this->mgis_integrator != nullptr) {
      this->AddDomainIntegrator(this->mgis_integrator);
    }
    //
    if (mfem_mgis::contains(
            p, NonLinearEvolutionProblemImplementationBase::NonLinearSolver)) {
      const auto [n, params] = extractFactoryArgument(
          throwing,
          mfem_mgis::get<Parameters>(
              throwing, p,
              NonLinearEvolutionProblemImplementationBase::NonLinearSolver));
      auto& f = NonLinearSolverFactory::get();
      this->solver = f.generate(ctx, n, *this, params) | or_raise;
    } else {
      this->solver = std::make_unique<NewtonSolver>(*this);
    }
  }  // end of NonLinearEvolutionProblemImplementation

  std::optional<real>
  NonLinearEvolutionProblemImplementation<false>::computePrediction(
      Context& ctx, const real t, const real dt) noexcept {
#ifdef MFEM_USE_PETSC
    // the prediction requires a linear solver, which cannot be set when PETSc
    // is used, so the prediction is not supported in that mode
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "prediction is not supported when PETSc is used");
    }
#endif /* MFEM_USE_PETSC */
    if (this->linear_solver.get() == nullptr) {
      return ctx.registerErrorMessage("linear solver not initialized");
    }
    const auto discardLinearSolverFailure = [this] {
      if (this->solver.get() != nullptr) {
        return this->solver->isLinearSolverFailureDiscarded();
      }
      return false;
    }();
    const auto oresult = ::mfem_mgis::computePrediction<false>(
        ctx, *this, *(this->linear_solver), t, dt, discardLinearSolverFailure);
    // defensive test: `this->solver` is always set by the constructor
    if (this->solver.get() != nullptr) {
      this->solver->setLinearSolver(*(this->linear_solver));
    }
    if (isInvalid(oresult)) {
      return {};
    }
    this->u1 = this->u0;
    this->u1 -= oresult->mdu->GetTrueVector();
    return oresult->initial_residual_norm;
  }  // end of computePrediction

  bool NonLinearEvolutionProblemImplementation<false>::addBoundaryCondition(
      Context& ctx,
      std::unique_ptr<AbstractDirichletBoundaryCondition> bc) noexcept {
    if (bc.get() == nullptr) {
      return ctx.registerErrorMessage("invalid boundary condition");
    }
    // a boundary condition bound to a problem shall not be added to another
    // problem
    if (const auto* m = bc->getLoadingEvolutionManager();
        (m != nullptr) && (m != &this->getLoadingEvolutionManager())) {
      return ctx.registerErrorMessage(
          "the boundary condition references another nonlinear evolution "
          "problem");
    }
    // the degrees of freedom must not be involved in a multi-point constraint.
    // They may be handled by another essential boundary condition, e.g. at the
    // corner of two adjacent boundaries
    if (!this->checkDofsAreNotShared(ctx, bc->getHandledDegreesOfFreedom(),
                                     nullptr)) {
      return false;
    }
    this->dirichlet_boundary_conditions.push_back(std::move(bc));
    return true;
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementation<false>::addBoundaryCondition(
      Context& ctx, std::unique_ptr<AbstractBoundaryCondition> f) noexcept {
    if (f.get() == nullptr) {
      return ctx.registerErrorMessage("invalid boundary condition");
    }
    // a boundary condition bound to a problem shall not be added to another
    // problem
    if (const auto* m = f->getLoadingEvolutionManager();
        (m != nullptr) && (m != &this->getLoadingEvolutionManager())) {
      return ctx.registerErrorMessage(
          "the boundary condition references another nonlinear evolution "
          "problem");
    }
    if (!f->addNonlinearFormIntegrator(ctx, *this, this->u1)) {
      return false;
    }
    this->boundary_conditions.push_back(std::move(f));
    return true;
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementation<false>::addPostProcessing(
      Context& ctx,
      std::unique_ptr<AbstractNonLinearEvolutionProblemPostProcessing<false>>
          p) noexcept {
    if (p.get() == nullptr) {
      return ctx.registerErrorMessage("invalid post-processing");
    }
    this->postprocessings.push_back(std::move(p));
    return true;
  }  // end of addPostProcessing

  bool NonLinearEvolutionProblemImplementation<false>::addPostProcessing(
      Context& ctx,
      const std::function<void(const real, const real)>& p) noexcept {
    if (!p) {
      return ctx.registerErrorMessage("invalid post-processing function");
    }
    auto ptr = make_unique<StdFunctionPostProcessing<false>>(ctx, p);
    if (isInvalid(ptr)) {
      return false;
    }
    return this->addPostProcessing(ctx, std::move(ptr));
  }  // end of addPostProcessing

  bool NonLinearEvolutionProblemImplementation<false>::addPostProcessing(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = PostProcessingFactory<false>::getFactory();
    return this->addPostProcessing(ctx, f.generate(ctx, n, *this, p));
  }  // end of addPostProcessing

  bool
  NonLinearEvolutionProblemImplementation<false>::executeInitialPostProcessings(
      Context& ctx, const real t) noexcept {
    for (auto& p : this->postprocessings) {
      if (!p->hasExecuteInitialPostProcessingAlreadyBeenCalled()) {
        if (!p->executeInitialPostProcessing(ctx, *this, t)) {
          return false;
        }
      }
    }
    return true;
  }  // end of executeInitialPostProcessings

  bool NonLinearEvolutionProblemImplementation<false>::executePostProcessings(
      Context& ctx, const real t, const real dt) noexcept {
    auto success = true;
    for (auto& p : this->postprocessings) {
      if (!p->execute(ctx, *this, t, dt)) {
        success = false;
      }
    }
    return success;
  }  // end of executePostProcessings

  Mesh<false>&
  NonLinearEvolutionProblemImplementation<false>::getMesh() noexcept {
    return this->fe_discretization.getMesh<false>();
  }  // end of getMesh

  const Mesh<false>& NonLinearEvolutionProblemImplementation<false>::getMesh()
      const noexcept {
    return this->fe_discretization.getMesh<false>();
  }  // end of getMesh

  const FiniteElementSpace<false>& NonLinearEvolutionProblemImplementation<
      false>::getFiniteElementSpace() const noexcept {
    return this->fe_discretization.getFiniteElementSpace<false>();
  }  // end of getFiniteElementSpace

  FiniteElementSpace<false>& NonLinearEvolutionProblemImplementation<
      false>::getFiniteElementSpace() noexcept {
    return this->fe_discretization.getFiniteElementSpace<false>();
  }  // end of getFiniteElementSpace

  bool NonLinearEvolutionProblemImplementation<false>::setLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    if (isInvalid(s)) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->updateLinearSolver(ctx, std::move(s));
    return true;
  }

  bool NonLinearEvolutionProblemImplementation<false>::setLinearSolver(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = LinearSolverFactory<false>::getFactory();
    auto& fespace = this->getFiniteElementSpace();
    auto s = f.generate(ctx, n, fespace, p);
    if (isInvalid(s)) {
      return false;
    }
    this->updateLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setLinearSolver

  bool
  NonLinearEvolutionProblemImplementation<false>::setEliminationLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    if (isInvalid(s)) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->updateEliminationLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setEliminationLinearSolver

  bool
  NonLinearEvolutionProblemImplementation<false>::setEliminationLinearSolver(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    const auto& f = LinearSolverFactory<false>::getFactory();
    auto& fespace = this->getFiniteElementSpace();
    auto s = f.generate(ctx, n, fespace, p);
    if (isInvalid(s)) {
      return false;
    }
    this->updateEliminationLinearSolver(ctx, std::move(s));
    return true;
  }  // end of setEliminationLinearSolver

  bool NonLinearEvolutionProblemImplementation<false>::integrate(
      const mfem::Vector& u,
      const IntegrationType it,
      const std::optional<real> odt) {
    if (this->mgis_integrator == nullptr) {
      return true;
    }
    const auto dt = this->mgis_integrator->getTimeIncrement();
    if (odt.has_value()) {
      this->mgis_integrator->setTimeIncrement(*odt);
    }
    const auto& pu = this->Prolongate(u);
    const auto& fespace = this->getFiniteElementSpace();
    mfem::Array<int> vdofs;
    mfem::Vector ue;
    for (size_type i = 0; i != fespace.GetNE(); ++i) {
      const auto& e = *(fespace.GetFE(i));
      auto& tr = *(fespace.GetElementTransformation(i));
      fespace.GetElementVDofs(i, vdofs);
      pu.GetSubVector(vdofs, ue);
      if (!this->mgis_integrator->integrate(e, tr, ue, it)) {
        this->mgis_integrator->setTimeIncrement(dt);
        return false;
      }
    }
    if (it != IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR) {
      this->hasStiffnessOperatorsBeenComputed = true;
    }
    this->mgis_integrator->setTimeIncrement(dt);
    return true;
  }  // end of integrate

  void NonLinearEvolutionProblemImplementation<false>::
      markDegreesOfFreedomHandledByDirichletBoundaryConditions(
          std::vector<size_type> dofs) {
    auto tmp = mfem::Array<size_type>(dofs.data(), dofs.size());
    this->SetEssentialTrueDofs(tmp);
  }  // end of markDegreesOfFreedomHandledByDirichletBoundaryConditions

  NonLinearEvolutionProblemImplementation<
      false>::~NonLinearEvolutionProblemImplementation() = default;

}  // end of namespace mfem_mgis
