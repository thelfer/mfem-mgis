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
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/FrictionAccumulation.hxx"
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
    // the prediction is friction-aware, see issue #593: the saturated loads
    // of the slipping nodes and the consistent friction tangent are added to
    // the prediction system, with the friction state carried over from the
    // previous resolution. The final resolution is unaffected: it
    // initializes the friction state from the beginning-of-step state and
    // overwrites the prediction. The friction machinery of the coupled
    // assemblies which the prediction shares with the resolution is present
    // (the tangential rows of the sticking nodes and the J_uc^f coupling
    // block): the sticking nodes are handled by the constraint rows, and
    // only the slipping nodes see their saturated load added here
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
    // the failure may be detected by some processes only: it is synchronized,
    // else the failing process would return while the others enter the
    // collective assembly, see the A6 audit finding
    auto operators_valid = isValid(operators);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      operators_valid = isTrueOnAllProcesses(fed, operators_valid);
    }
#endif /* MFEM_USE_MPI */
    if (!operators_valid) {
      return ctx.registerErrorMessage("linearized operators failure");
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
    // a boundary condition may fail on some processes only, e.g. if its
    // degrees of freedom are handled by one process: the whole loop is run on
    // all the processes and the combined status is synchronized, else the
    // failing process would return while the others enter the collective
    // assembly, skipping the remaining boundary conditions, see the A6 audit
    // finding
    auto bc_success = true;
    for (const auto& bc : p.getBoundaryConditions()) {
      if (!bc->addLinearFormIntegrators(ctx, a, b, u0_local, t, dt)) {
        bc_success = false;
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      bc_success = isTrueOnAllProcesses(fed, bc_success);
    }
#endif /* MFEM_USE_MPI */
    if (!bc_success) {
      return ctx.registerErrorMessage(
          "boundary condition linear form failure");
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
    // the increment is computed from the unknowns at the beginning of the time
    // step, and not from the value imposed at this time: both differ if the
    // imposed value does not vanish at the beginning of the first time step or
    // if the boundary condition has been added since the last time step.
    // a boundary condition may fail on some processes only, e.g. if its
    // degrees of freedom are handled by one process
    const auto& dirichlet_bcs = p.getDirichletBoundaryConditions();
    auto imposed_values = mfem::Vector(u0);
    const auto imposed_values_success = std::all_of(
        dirichlet_bcs.begin(), dirichlet_bcs.end(),
        [&ctx, &imposed_values, t, dt](const auto& bc) {
          return bc->updateImposedValues(ctx, imposed_values, t + dt);
        });
    if (!isTrueOnAllProcesses(fed, imposed_values_success)) {
      return {};
    }
    // we impose the opposite of the displacement increment
    for (const auto i : essential_dofs) {
      mdu_values[i] = u0[i] - imposed_values[i];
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
    // the prediction is an iteration of the constrained Newton solver which
    // starts from u_0 + g. The projected residual r_p is T^T (B + A g), where B
    // is the residual of the problem at u_0 for the loads at the end of the
    // time step, completed by the contribution T^T M^T (lambda - W d~) of the
    // constraints enforced by Lagrange multipliers, see
    // `ConstrainedNewtonSolver::computeResidual`
    const auto R = enforcement.multiplier_matrix.Height();
    mfem::Vector r(N_true);
    A.Mult(g, r);
    r += B;
    // snapshot of the residual at the beginning of the time step, before the
    // friction loads are added: it feeds the reference norm, which must not
    // be cancelled down to round-off by the friction loads, see below
    auto r_pre_fric = r;
    // === the friction contributions of the contact constraints involving
    // friction are added to the prediction residual and to the prediction
    // stiffness, see issue #593. The saturated loads of the slipping nodes
    // enter the residual, the consistent friction tangent enters the
    // stiffness, and the friction state is the one carried over from the
    // previous resolution: the prediction does not initialize it, so the
    // slip is measured from the reference state of the previous resolution
    // and the stick/slip statuses are the converged ones. The final
    // resolution is unaffected: it re-initializes the friction state from
    // the beginning-of-step state and overwrites the prediction. The normal
    // forces which set the friction bound are the multipliers of the
    // constraints enforced by Lagrange multipliers, warm started by the
    // previous resolution, and a back-computed estimate for the constraints
    // enforced by elimination, recovered from the raw residual of the
    // prediction, the estimate of the solver not being available at
    // prediction time
    mfem::SparseMatrix* friction_tangent = nullptr;
    auto friction_tangent_storage = std::unique_ptr<mfem::SparseMatrix>{};
    auto has_friction_contacts = false;
    auto has_elimination_friction_contacts = false;
    for (const auto& c : constraints) {
      if (const auto* const contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          has_friction_contacts = true;
          if (c->getStrategy() == Strategy::Elimination) {
            has_elimination_friction_contacts = true;
          }
        }
      }
    }
    if (has_friction_contacts) {
      // the friction forces are evaluated at the beginning of the time step
      auto friction_forces = mfem::Vector(N_true);
      friction_forces = 0.0;
      friction_tangent_storage =
          std::make_unique<mfem::SparseMatrix>(N_true, N_true);
      auto estimate = mfem::Vector{};
      if (has_elimination_friction_contacts) {
        // the normal forces of the constraints enforced by elimination are
        // back-computed from the raw residual, as the multiplier estimate of
        // the constrained Newton solver is not available at prediction time
        backComputeMultipliers(constraints, enforcement, r, estimate);
      }
      auto friction_success = addFrictionContributions(
          ctx, constraints, u0_true, friction_forces,
          *friction_tangent_storage, enforcement,
          has_elimination_friction_contacts ? &estimate : nullptr);
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // the failure may be detected by some processes only: it is
        // synchronized, else the failing process would return while the
        // others enter the collective assembly
        friction_success = isTrueOnAllProcesses(fed, friction_success);
      }
#endif /* MFEM_USE_MPI */
      if (!friction_success) {
        return ctx.registerErrorMessage(
            "computePrediction: the friction contributions could not be "
            "added");
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // in parallel computations, the essential degrees of freedom are
        // primary degrees of freedom: their residual, zeroed by the
        // prediction system, must not receive the friction forces, which
        // the essential boundary conditions balance, as in
        // ConstrainedNewtonSolver::computeResidual
        for (const auto i : essential_dofs) {
          friction_forces[i] = real{0};
        }
      }
#endif /* MFEM_USE_MPI */
      r += friction_forces;
      // the decision to reduce and add the friction tangent in
      // reducedJacobianParallel is collective: it must be the same on all
      // the processes, a process whose friction tangent vanishes, e.g.
      // because all its contacted nodes stick, carrying an empty matrix,
      // which contributes nothing to the sum, as in
      // ConstrainedNewtonSolver::getJacobian
      auto local_tangent =
          (friction_tangent_storage->MaxNorm() != real{}) ? 1 : 0;
      auto any_tangent = local_tangent;
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        any_tangent = isTrueOnAnyProcess(fespace.GetComm(), local_tangent != 0)
                          ? 1
                          : 0;
      }
#endif /* MFEM_USE_MPI */
      if (any_tangent != 0) {
        // finalize the friction tangent and strip the essential degrees of
        // freedom from it in parallel computations, as in the solver
        finalizeFrictionTangent(*friction_tangent_storage, essential_dofs,
                                parallel);
        friction_tangent = friction_tangent_storage.get();
      }
    }
    // the branch must be the same on all the processes, else the collective
    // calls would not be synchronized: a process may own no multiplier row
    // even though another process does, e.g. when the rows of a constraint
    // are distributed over the processes
    auto has_multipliers = R != 0;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      has_multipliers = isTrueOnAnyProcess(fespace.GetComm(), has_multipliers);
    }
#endif /* MFEM_USE_MPI */
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      if (has_multipliers) {
        // same characteristic stiffness as
        // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
        // reference norm must weigh the multiplier constraints with the
        // stiffness of their own degrees of freedom, row by row, the remote
        // columns of the extra rows being gathered with an allgatherv, see
        // ConstraintEnforcement::computeMultiplierRowStiffnesses
        enforcement.computeMultiplierRowStiffnesses(fespace.GetComm(), A);
      }
    } else
#endif /* MFEM_USE_MPI */
    if (R != 0) {
      // same characteristic stiffness as
      // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
      // reference norm must weigh the multiplier constraints with the
      // stiffness of their own degrees of freedom
      auto diagonal = mfem::Vector{};
      A.GetDiag(diagonal);
      enforcement.computeMultiplierRowStiffnesses(diagonal);
    }
    // the augmented multiplier contribution of the constraints enforced by
    // Lagrange multipliers, which is processor-local. In parallel computations
    // it must not enter the right-hand side of the coupled system, which is
    // assembled processor-locally: a process owning no multiplier row would
    // solve a different system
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
    //
    // The reference norm is the norm of the residual at the beginning of the
    // time step, before the friction loads are added: the friction loads and
    // the constraint lifting can cancel it down to round-off, when the
    // beginning-of-step state is in equilibrium with the carried-over
    // friction, e.g. a time step at constant load after a slip, and a
    // round-off-level reference norm would make the convergence goal
    // unreachable, the Newton residual stalling at the machine precision
    // above it, see issue #593. The reactions of the constraints and the
    // essential degrees of freedom, which are not primary degrees of freedom
    // in sequential computations, are excluded from it
    mfem::Vector r_ref = r_pre_fric;
    enforcement.multiplierTransposeAction(v, r_ref);
    auto r_p_ref =
        mfem::Vector(parallel ? N_true : enforcement.primaryDofs().Size());
    enforcement.projectTranspose(r_ref, r_p_ref);
    const auto norm = [&r_p_ref, &fespace, &essential_dofs] {
      if constexpr (parallel) {
        for (const auto i : essential_dofs) {
          r_p_ref[i] = real{0};
        }
        return std::sqrt(
            mfem::InnerProduct(fespace.GetComm(), r_p_ref, r_p_ref));
      } else {
        return std::sqrt(mfem::InnerProduct(r_p_ref, r_p_ref));
      }
    }();
    // the residual of the prediction system: completed by the friction loads
    // added to r above, and by the augmented multiplier contribution
    mfem::Vector r_norm = r;
    enforcement.multiplierTransposeAction(v, r_norm);
    auto r_p =
        mfem::Vector(parallel ? N_true : enforcement.primaryDofs().Size());
    enforcement.projectTranspose(r_norm, r_p);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the essential degrees of freedom are excluded from the right-hand side
      // of the prediction system: their values are imposed exactly afterwards
      for (const auto i : essential_dofs) {
        r_p[i] = real{0};
      }
    }
#endif /* MFEM_USE_MPI */
    // same choice of the linear solver as the constrained Newton solver: the
    // elimination linear solver of the problem when present, the main one
    // otherwise, for the reduced system arising from the elimination of the
    // constraints; the coupled KKT system is solved with the main linear
    // solver, or the one selected by the LinearSolver method parameter, see
    // `ConstrainedNewtonSolver::getCorrectionLinearSolver`
    auto* const elimination_solver = p.getEliminationLinearSolver();
    auto& reduced_solver =
        has_multipliers
            ? enforcement.getLinearSolver(ls)
            : enforcement.getLinearSolver((elimination_solver != nullptr)
                                              ? *elimination_solver
                                              : ls);
    // increment of the primary degrees of freedom
    auto du_p = mfem::Vector(r_p.Size());
    if ((!parallel) && (r_p.Size() == 0)) {
      // all the degrees of freedom are imposed by the constraints and by the
      // Dirichlet boundary conditions: the increment is `g`
    } else if (!has_multipliers) {
      // no multiplier constraint: the prediction is the solution of the
      // reduced system
      if constexpr (parallel) {
        // the consistent friction tangent of the slipping nodes, if any, is
        // reduced with the same elimination operator and added to the
        // reduced jacobian, as in ConstrainedNewtonSolver::getJacobian
        reduced_solver.SetOperator(
            *enforcement.reducedJacobianParallel(A, friction_tangent));
      } else {
        auto* const J_red = enforcement.reducedJacobian(A);
        if (friction_tangent != nullptr) {
          enforcement.addToReducedJacobian(*friction_tangent);
        }
        reduced_solver.SetOperator(*J_red);
      }
      r_p *= real{-1};
      reduced_solver.Mult(r_p, du_p);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
    } else {
      // multiplier constraints: the coupled KKT system is solved. In parallel
      // computations, the multiplier unknowns are interleaved with the
      // degrees of freedom of the process owning their constraint rows, see
      // ConstraintEnforcement::assembleCoupledSystemParallel
      if constexpr (parallel) {
        enforcement.prepareProjector(A);
        // the consistent friction tangent of the slipping nodes, if any, is
        // reduced with the same elimination operator and added to the
        // reduced jacobian, as in ConstrainedNewtonSolver::getJacobian
        auto* J_red = enforcement.reducedJacobianParallel(A, friction_tangent);
        mfem::Vector b_coupled;
        // the first block right-hand side follows from the stationarity of
        // the prediction system at the predicted unknowns, as in the
        // sequential case: the residual of the problem at u_0 is B, the
        // residual of the prediction system at u_0 + g + P du_p is
        // B + A (g + P du_p), whose projection is P^T (B + A g) + P^T A P du_p;
        // the processor-local multiplier contribution is excluded, see above
        // the multiplier right-hand side is the lifted right-hand side `d~`:
        // the particular solution is passed as the current estimate of the
        // unknowns, so that `d_M - M u` reduces to `d~`, while the slip
        // direction of the friction coupling is evaluated at the beginning of
        // the time step, where the friction loads of the prediction are
        // evaluated, see finding 6.1 of the audit of the RigidBodyContact code
        auto r_p_kkt = mfem::Vector(N_true);
        enforcement.projectTranspose(r, r_p_kkt);
        auto* K = enforcement.assembleCoupledSystemParallel(*J_red, r_p_kkt, g,
                                                            b_coupled,
                                                            &u0_true);
        if (K == nullptr) {
          // the coupled KKT system could not be assembled, see the A10 audit
          // finding
          std::ignore = ctx.registerErrorMessage(
              "computePrediction: the coupled KKT system could not be "
              "assembled");
          return {};
        }
        reduced_solver.SetOperator(*K);
        auto x_coupled = mfem::Vector(N_true + R);
        reduced_solver.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) &&
            (!hasConverged(reduced_solver))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the predicted Lagrange multipliers warm start the next resolution.
        // The first block of the coupled system reads
        // `K du_p + B^T W B du_p + B^T S x = -P^T r` and its second block
        // enforces `B du_p = d~`, hence the residual of the constrained
        // Newton solver at the predicted unknowns vanishes if and only if
        // the multipliers are set to `W d~ + S x`: the same convention as
        // the sequential branch
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] =
              enforcement.getMultiplierRowWeight(row) *
                  enforcement.lifted_multiplier_rhs[row] +
              enforcement.getMultiplierRowScale(row) *
                  x_coupled[N_true + row];
        }
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
      } else {
        // the prediction solves the coupled KKT system
        //   [[T^T A T + B^T W B, B^T S], [S B, 0]] [du_p; S^-1 dlambda]
        //     = [-r_p; S (d~ - B u_p)],
        // where the multiplier rows are weighted and scaled, so that the
        // system is well conditioned for the iterative linear solvers whatever
        // the units. The right-hand side passed to the enforcement being the
        // increment of the imposed values, the increment of the unknowns is
        // computed from zero: a null solution is passed, while the slip
        // direction of the friction coupling is evaluated at the beginning of
        // the time step, where the friction loads of the prediction are
        // evaluated, see finding 6.1 of the audit of the RigidBodyContact code
        mfem::SparseMatrix A_coupled;
        mfem::Vector b_coupled;
        auto u_null = mfem::Vector(N_true);
        u_null = 0.0;
        auto* const J_red = enforcement.reducedJacobian(A);
        if (friction_tangent != nullptr) {
          // the consistent friction tangent of the slipping nodes is added
          // to the reduced jacobian, as in
          // ConstrainedNewtonSolver::getJacobian
          enforcement.addToReducedJacobian(*friction_tangent);
        }
        enforcement.assembleCoupledSystem(*J_red, r_p, u_null, A_coupled,
                                          b_coupled, &u0_true);
        reduced_solver.SetOperator(A_coupled);
        auto x_coupled = mfem::Vector(r_p.Size() + R);
        reduced_solver.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) &&
            (!hasConverged(reduced_solver))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
        // the predicted Lagrange multipliers warm start the next resolution
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] +=
              enforcement.getMultiplierRowScale(row) *
              x_coupled[du_p.Size() + row];
        }
      }
    }
    // the increment of the unknowns is g + T du_p, and `mdu` is its opposite,
    // as the solution at the end of the time step is u_0 - mdu
    enforcement.lift(du_p, X);
    X += g;
    X *= real{-1};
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
    // all the post-processings are called, even if one of them failed, as in
    // executePostProcessings: a failure may be local to a process and the next
    // post-processings may be collective
    auto success = true;
    for (auto& p : this->postprocessings) {
      if (!p->hasExecuteInitialPostProcessingAlreadyBeenCalled()) {
        if (!p->executeInitialPostProcessing(ctx, *this, t)) {
          success = false;
        }
      }
    }
    return success;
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
    // all the post-processings are called, even if one of them failed, as in
    // executePostProcessings: a failure may be local to a process and the next
    // post-processings may be collective
    auto success = true;
    for (auto& p : this->postprocessings) {
      if (!p->hasExecuteInitialPostProcessingAlreadyBeenCalled()) {
        if (!p->executeInitialPostProcessing(ctx, *this, t)) {
          success = false;
        }
      }
    }
    return success;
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
