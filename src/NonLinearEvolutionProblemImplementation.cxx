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
    // === the multi-point constraints are enforced by elimination ===
    // the prediction solves the linearized system on the states satisfying
    // the constraints at the end of the time step: u = g + T du_p, where g
    // is a particular solution of C g = d(t + dt) - C u_0 and T is a lifting
    // map such that C T = 0. As B is the residual at u_0 for the loads at the
    // end of the time step, the reduced system T^T A T du_p = -T^T (B + A g)
    // is solved with the linear solver. The exposed rows of the unilateral
    // constraints (active set of the previous resolution) are used and the
    // enforcement strategies are ignored: elimination is a valid enforcement
    // of any constraint set, as guaranteed by the guards of
    // addBoundaryCondition, and it works in sequential and in parallel
    // computations. The coarse couplings of the parallel projection are
    // skipped: the prediction is an approximate initial guess, the
    // constrained Newton solver enforcing the constraints exactly.
    //
    // a block of constraints: the slaved degrees of freedom, one per row,
    // and the elimination map expressing them through the primary degrees of
    // freedom of the block
    struct PredictionBlock {
      //! \brief the constraint owning the block
      const AbstractConstraint* constraint;
      //! \brief index of the first row of the block in the constraint matrix
      int first_row;
      //! \brief index of the last row of the block, excluded
      int last_row;
      //! \brief slaved degrees of freedom
      mfem::Array<int> secondary;
      //! \brief primary degrees of freedom involved in the block
      mfem::Array<int> primary;
      //! \brief elimination map `-B_s^{-1} B_p`
      mfem::DenseMatrix elimination_map;
    };
    std::vector<std::unique_ptr<mfem::Eliminator>> eliminators;
    std::vector<PredictionBlock> blocks;
    for (const auto& c : constraints) {
      const auto& Bc = c->getConstraintMatrix();
      if (Bc.Height() == 0) {
        // no exposed row: the active set of a unilateral constraint may be
        // empty and, in parallel computations, a process may own no
        // constrained degree of freedom
        continue;
      }
      const auto& rs = c->getRowStarts();
      if (rs.Size() < 2 || rs[0] != 0 || rs[rs.Size() - 1] != Bc.Height()) {
        return ctx.registerErrorMessage(
            "prediction: invalid constraint row starts");
      }
      for (int k = 0; k + 1 != rs.Size(); ++k) {
        const int first_row = rs[k];
        const int last_row = rs[k + 1];
        if (last_row <= first_row) {
          continue;
        }
        // slaved degrees of freedom: the first nonzero of each row that has
        // not been slaved by a previous row of the same block, as done by
        // MFEM's EliminationSolver and ConstrainedNewtonSolver
        auto secondary = mfem::Array<int>{};
        std::set<size_type> secondary_block;
        for (int r = first_row; r != last_row; ++r) {
          int found = -1;
          for (int j = 0; j != Bc.RowSize(r); ++j) {
            const int col = Bc.GetRowColumns(r)[j];
            if (std::abs(Bc.GetRowEntries(r)[j]) > 1.0e-12 &&
                secondary_block.find(col) == secondary_block.end()) {
              found = col;
              break;
            }
          }
          if (found < 0) {
            return ctx.registerErrorMessage(
                "prediction: degenerate constraint row");
          }
          secondary_block.insert(found);
          secondary.Append(found);
        }
        auto rows = mfem::Array<int>{};
        for (int r = first_row; r != last_row; ++r) {
          rows.Append(r);
        }
        // columns involved in the block; the primary ones are the columns
        // which do not belong to the slaved degrees of freedom
        auto columns = std::set<size_type>{};
        for (int r = first_row; r != last_row; ++r) {
          for (int j = 0; j != Bc.RowSize(r); ++j) {
            columns.insert(Bc.GetRowColumns(r)[j]);
          }
        }
        auto primary = mfem::Array<int>{};
        for (const auto col : columns) {
          if (secondary_block.find(col) == secondary_block.end()) {
            primary.Append(col);
          }
        }
        eliminators.push_back(
            std::make_unique<mfem::Eliminator>(Bc, rows, primary, secondary));
        mfem::DenseMatrix elimination_map;
        eliminators.back()->ExplicitAssembly(elimination_map);
        blocks.push_back(PredictionBlock{c.get(),   first_row, last_row,
                                         std::move(secondary), std::move(primary),
                                         std::move(elimination_map)});
      }
    }
    //
    // particular solution `g` of `C g = d(t + dt) - C u_0`, block per block
    const mfem::Vector& u0_true = u0_local.GetTrueVector();
    const auto N = fespace.GetTrueVSize();
    mfem::Vector g(N);
    g = 0.0;
    for (std::size_t k = 0; k != blocks.size(); ++k) {
      const auto& blk = blocks[k];
      const auto& Bc = blk.constraint->getConstraintMatrix();
      const auto& d1 = blk.constraint->getConstraintRHS();
      const auto n_rows = blk.last_row - blk.first_row;
      auto Bu0 = mfem::Vector(Bc.Height());
      Bc.Mult(u0_true, Bu0);
      auto dd = mfem::Vector(n_rows);
      auto subg = mfem::Vector(n_rows);
      for (int r = 0; r != n_rows; ++r) {
        dd[r] = d1[blk.first_row + r] - Bu0[blk.first_row + r];
      }
      eliminators[k]->LagrangeSecondary(dd, subg);
      for (int r = 0; r != n_rows; ++r) {
        g[blk.secondary[r]] = subg[r];
      }
    }
    //
    // right-hand side w = -(B + A g), and its projection on the states
    // satisfying the constraints
    mfem::Vector w(B.Size());
    A.Mult(g, w);
    w += B;
    w *= real{-1};
    mfem::Vector w_red;
    // the linear solver used for the reduced system arising from the
    // elimination of the multi-point constraints: the elimination linear
    // solver of the problem when present, the main one otherwise, as in
    // `ConstrainedNewtonSolver`; reusing the main linear solver is sound when
    // it is a direct solver, see the validation performed by the problem setup
    auto* const elimination_solver = p.getEliminationLinearSolver();
    auto& reduced_solver =
        (elimination_solver != nullptr) ? *elimination_solver : ls;
    //
    // primary degrees of freedom: all the degrees of freedom which are
    // neither slaved by a constraint nor handled by a Dirichlet boundary
    // condition
    const std::set<size_type> essential_set{essential_dofs.begin(),
                                            essential_dofs.end()};
    auto secondary_set = std::set<size_type>{};
    for (const auto& blk : blocks) {
      for (const auto s : blk.secondary) {
        secondary_set.insert(s);
      }
    }
    auto primary = mfem::Array<int>{};
    for (int i = 0; i != N; ++i) {
      if (secondary_set.find(i) == secondary_set.end() &&
          essential_set.find(i) == essential_set.end()) {
        primary.Append(i);
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the reduction is performed with the processor-local projection
      // operator associated with the elimination
      mfem::Array<mfem::Eliminator*> eliminator_ptrs;
      for (const auto& e : eliminators) {
        eliminator_ptrs.Append(e.get());
      }
      auto projector = std::make_unique<mfem::EliminationProjection>(
          A, eliminator_ptrs);
      w_red.SetSize(N);
      projector->MultTranspose(w, w_red);
      auto* P_sparse = projector->AssembleExact();
      mfem::HypreParMatrix P_hypre(A.GetComm(), A.GetGlobalNumRows(),
                                   A.GetRowStarts(), P_sparse);
      P_hypre.CopyRowStarts();
      P_hypre.CopyColStarts();
      auto* Jred = mfem::RAP(&A, &P_hypre);
      // the rows associated with the slaved degrees of freedom are zero rows,
      // replaced by identity rows so that the system remains square and
      // nonsingular
      Jred->EliminateZeroRows();
      Jred->CopyRowStarts();
      Jred->CopyColStarts();
      delete P_sparse;
      reduced_solver.SetOperator(*Jred);
      auto du_p = mfem::Vector(N);
      reduced_solver.Mult(w_red, du_p);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
      delete Jred;
      // lifting the solution back to the full space: the increment of the
      // unknowns is g + P du_p, and `mdu` is its opposite, as the solution
      // at the end of the time step is u_0 - mdu
      projector->Mult(du_p, X);
      X += g;
      X *= real{-1};
    } else
#endif /* MFEM_USE_MPI */
    {
      // sequential computations: the lifting map T
      mfem::SparseMatrix T(N, primary.Size());
      std::map<size_type, size_type> primary_index;
      for (int i = 0; i != primary.Size(); ++i) {
        const auto p_i = primary[i];
        T.Add(p_i, i, 1.0);
        primary_index[p_i] = i;
      }
      for (const auto& blk : blocks) {
        for (int r = 0; r != blk.secondary.Size(); ++r) {
          const auto s = blk.secondary[r];
          for (int j = 0; j != blk.primary.Size(); ++j) {
            const auto pcol = blk.primary[j];
            const auto ip = primary_index.find(pcol);
            if (ip == primary_index.end()) {
              return ctx.registerErrorMessage(
                  "prediction: internal error while building the lifting map");
            }
            T.Add(s, ip->second, blk.elimination_map(r, j));
          }
        }
      }
      T.Finalize();
      auto* Tt = mfem::Transpose(T);
      w_red.SetSize(primary.Size());
      Tt->Mult(w, w_red);
      delete Tt;
      auto* TtJ = mfem::TransposeMult(T, A);
      auto* Jred = mfem::Mult(*TtJ, T);
      delete TtJ;
      reduced_solver.SetOperator(*Jred);
      auto du_p = mfem::Vector(primary.Size());
      reduced_solver.Mult(w_red, du_p);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
      // lifting the solution back to the full space: the increment of the
      // unknowns is g + T du_p, and `mdu` is its opposite, as the solution
      // at the end of the time step is u_0 - mdu
      T.Mult(du_p, X);
      X += g;
      X *= real{-1};
      delete Jred;
    }
    //
    // an iterative linear solver only approximates the imposed increments,
    // which are known exactly
    for (const auto i : essential_dofs) {
      X[i] = mdu_values[i];
    }
    a.RecoverFEMSolution(X, b, *mdu);
    //
    // the norm is the one of the projected residual, as in the non linear
    // solver: the reactions of the constraints are excluded. The essential
    // degrees of freedom are excluded too (they are not part of the projected
    // residual in sequential computations)
    const auto norm = [&w_red, &fespace, &essential_dofs] {
      if constexpr (parallel) {
        for (const auto i : essential_dofs) {
          w_red[i] = real{0};
        }
        return std::sqrt(
            mfem::InnerProduct(fespace.GetComm(), w_red, w_red));
      } else {
        return std::sqrt(mfem::InnerProduct(w_red, w_red));
      }
    }();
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
