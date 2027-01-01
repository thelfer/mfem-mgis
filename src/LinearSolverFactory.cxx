/*!
 * \file   src/LinearSolverFactory.cxx
 * \brief  This file implements the `LinearSolverFactory` class
 * \author Thomas Helfer
 * \date   24/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <utility>
#include <optional>
#include <cstdlib>
#include "mfem/linalg/solvers.hpp"
#include "mfem/linalg/petsc.hpp"
#include "mfem/config/config.hpp"
#include "mfem/fem/fespace.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#endif /* MFEM_USE_MPI */
#ifdef MFEM_USE_MUMPS
#include "mfem/linalg/mumps.hpp"
#endif
#include "MGIS/Raise.hxx"
#include "MGIS/Contract.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/RebuildingLinearSolver.hxx"

#ifdef MFEM_USE_MPI

namespace mfem_mgis::internals {

  /*!
   * \brief BoomerAMG preconditioner for a system of equations
   *
   * For unknowns ordered by nodes, `HypreBoomerAMG::SetSystemsOptions` gives
   * hypre the component of each unknown. This description depends on the size
   * of the operator and is lost by `HypreBoomerAMG::SetOperator`, so the
   * systems options are set again for each new operator.
   */
  struct SystemHypreBoomerAMG final : public mfem::HypreBoomerAMG {
    /*!
     * \brief constructor
     * \param[in] s: finite element space
     */
    explicit SystemHypreBoomerAMG(const FiniteElementSpace<true>& s)
        : number_of_components(s.GetVDim()),
          ordered_by_nodes(s.GetOrdering() == mfem::Ordering::byNODES) {}
    //! \brief set the operator and the systems options
    void SetOperator(const mfem::Operator& op) override {
      mfem::HypreBoomerAMG::SetOperator(op);
      this->SetSystemsOptions(this->number_of_components,
                              this->ordered_by_nodes);
    }

   private:
    //! \brief number of components of the unknowns
    const int number_of_components;
    //! \brief if the unknowns are ordered by nodes
    const bool ordered_by_nodes;
  };  // end of struct SystemHypreBoomerAMG

#if MFEM_HYPRE_VERSION >= 21900
  /*!
   * \brief HypreILU preconditioner which keeps its options
   *
   * `HypreILU::SetOperator` destroys and recreates the underlying hypre
   * object (`ResetILUPrecond`) and restores the default options, so the
   * options (print level, level of fill) are lost whenever a new operator
   * is set. They are applied again after each call to `SetOperator`.
   */
  struct ConfiguredHypreILU final : public mfem::HypreILU {
    /*!
     * \brief constructor
     * \param[in] l: print level, if any
     * \param[in] f: level of fill, if any
     */
    ConfiguredHypreILU(const std::optional<int> l, const std::optional<int> f)
        : print_level(l), level_of_fill(f) {
      this->applyOptions();
    }
    //! \brief set the operator and restore the options
    void SetOperator(const mfem::Operator& op) override {
      mfem::HypreILU::SetOperator(op);
      this->applyOptions();
    }

   private:
    //! \brief apply the options to the underlying hypre object
    void applyOptions() {
      if (isValid(this->print_level)) {
        this->SetPrintLevel(*(this->print_level));
      }
      if (isValid(this->level_of_fill)) {
        this->SetLevelOfFill(*(this->level_of_fill));
      }
    }
    //! \brief print level
    const std::optional<int> print_level;
    //! \brief level of fill
    const std::optional<int> level_of_fill;
  };  // end of struct ConfiguredHypreILU

#endif /* MFEM_HYPRE_VERSION >= 21900 */

}  // end of namespace mfem_mgis::internals

#endif /* MFEM_USE_MPI */

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  [[nodiscard]] static std::unique_ptr<LinearSolverPreconditioner>
  setHypreBoomerAMGPreconditioner(Context& ctx,
                                  FiniteElementSpace<true>& fespace,
                                  const Parameters& opts) noexcept {
    using Problem = AbstractNonLinearEvolutionProblem;
    auto amg = std::make_unique<mfem::HypreBoomerAMG>();
    if (!checkParameters(
            ctx, opts,
            std::vector<std::string>{"Strategy", "StrongThreshold",
                                     Problem::SolverVerbosityLevel})) {
      return {};
    }
    if (contains(opts, "Strategy")) {
      const auto ostrategy = get<std::string>(ctx, opts, "Strategy");
      if (isInvalid(ostrategy)) {
        return {};
      }
      if (*ostrategy == "Elasticity") {
        if (fespace.GetOrdering() == mfem::Ordering::byVDIM) {
          amg->SetElasticityOptions(&fespace);
        } else {
          // the elasticity version of BoomerAMG requires Ordering::byVDIM
          if (fespace.GetMyRank() == 0) {
            warning(ctx.log(),
                    "setLinearSolverParameters: strategy 'Elasticity' of "
                    "preconditioner HypreBoomerAMG requires unknowns ordered "
                    "by vector dimension (i.e. the parameter "
                    "'FiniteElementSpaceOrdering' must be set to 'byVDIM'), "
                    "using strategy 'System' instead");
          }
          amg = std::make_unique<internals::SystemHypreBoomerAMG>(fespace);
        }
      } else if (*ostrategy == "System") {
        amg = std::make_unique<internals::SystemHypreBoomerAMG>(fespace);
      } else if (*ostrategy != "None") {
        return ctx.registerErrorMessage(
            "setLinearSolverParameters: "
            "invalid strategy '" +
            *ostrategy + "' for preconditioner HypreBoomerAMG");
      }
    } else {
      // without the `Strategy` option, a system AMG is used for vector
      // unknowns
      if (fespace.GetVDim() > 1) {
        amg = std::make_unique<internals::SystemHypreBoomerAMG>(fespace);
      }
    }
    if (contains(opts, "StrongThreshold")) {
      const auto osth = get<double>(ctx, opts, "StrongThreshold");
      if (isInvalid(osth)) {
        return {};
      }
      if (*osth < 0 || *osth > 1) {
        return ctx.registerErrorMessage(
            "setLinearSolverParameters: "
            "invalid value of \"StrongThreshold\" ()" +
            std::to_string(*osth) +
            ") for preconditioner HypreBoomerAMG. Should be between 0 "
            "(included) and 1 (included)");
      }
      amg->SetStrengthThresh(*osth);
    }
    if (contains(opts, Problem::SolverVerbosityLevel)) {
      const auto olvl = get<int>(ctx, opts, Problem::SolverVerbosityLevel);
      if (isInvalid(olvl)) {
        return {};
      }
      amg->SetPrintLevel(*olvl);
    }
    return amg;
  }  // end of setHypreBoomerAMGPreconditioner

  [[nodiscard]] static std::unique_ptr<LinearSolverPreconditioner>
  setHypreEuclidPreconditioner(Context& ctx,
                               FiniteElementSpace<true>& p,
                               const Parameters& opts) {
    using Problem = AbstractNonLinearEvolutionProblem;
    if (!checkParameters(ctx, opts, {Problem::SolverVerbosityLevel})) {
      return {};
    }
    auto euclid = std::make_unique<mfem::HypreEuclid>(p.GetComm());
    return euclid;
  }  // end of setHypreEuclidPreconditioner

  [[nodiscard]] static std::unique_ptr<LinearSolverPreconditioner>
  setHypreILUPreconditioner(Context& ctx,
                            FiniteElementSpace<true>&,
                            const Parameters& opts) {
#if MFEM_HYPRE_VERSION >= 21900
    using Problem = AbstractNonLinearEvolutionProblem;
    if (!checkParameters(ctx, opts,
                         std::vector<std::string>{Problem::SolverVerbosityLevel,
                                                  "HypreILULevelOfFill"})) {
      return {};
    }
    auto print_level = std::optional<int>{};
    if (contains(opts, Problem::SolverVerbosityLevel)) {
      const auto olvl = get<int>(ctx, opts, Problem::SolverVerbosityLevel);
      if (isInvalid(olvl)) {
        return {};
      }
      print_level = *olvl;
    }
    auto level_of_fill = std::optional<int>{};
    if (contains(opts, "HypreILULevelOfFill")) {
      const auto olvl = get<int>(ctx, opts, "HypreILULevelOfFill");
      if (isInvalid(olvl)) {
        return {};
      }
      level_of_fill = *olvl;
    }
    return std::make_unique<internals::ConfiguredHypreILU>(print_level,
                                                           level_of_fill);
#else  /*  HYPRE_OLD_VERSION */
    return ctx.registerErrorMessage(
        "Support for HypreILU is not available with this version of MFEM");
#endif /* HYPRE_OLD_VERSION */
  }    // end of setHypreILUPreconditioner

  [[nodiscard]] static std::unique_ptr<LinearSolverPreconditioner>
  setHypreParaSailsPreconditioner(Context& ctx,
                                  FiniteElementSpace<true>& p,
                                  const Parameters& opts) {
    using Problem = AbstractNonLinearEvolutionProblem;
    if (!checkParameters(ctx, opts, {Problem::SolverVerbosityLevel})) {
      return {};
    }
    return std::make_unique<mfem::HypreParaSails>(p.GetComm());
  }  // end of setHypreParaSailsPreconditioner

  [[nodiscard]] static std::unique_ptr<LinearSolverPreconditioner>
  setHypreDiagScalePreconditioner(Context& ctx,
                                  FiniteElementSpace<true>&,
                                  const Parameters& opts) {
    using Problem = AbstractNonLinearEvolutionProblem;
    if (!checkParameters(ctx, opts, {Problem::SolverVerbosityLevel})) {
      return {};
    }
    return std::make_unique<mfem::HypreDiagScale>();
  }   // end of setHypreDiagScalePreconditioner
#else /* MFEM_USE_MPI */

  [[noreturn]] std::unique_ptr<LinearSolverPreconditioner>
  setHypreBoomerAMGPreconditioner(Context&,
                                  FiniteElementSpace<true>&,
                                  const Parameters&) {
    reportUnsupportedParallelComputations();
  }  // end of setHypreBoomerAMGPreconditioner

  [[noreturn]] std::unique_ptr<LinearSolverPreconditioner>
  setHypreEuclidPreconditioner(Context&,
                               FiniteElementSpace<true>&,
                               const Parameters&) {
    reportUnsupportedParallelComputations();
  }  // end of setHypreEuclidPreconditioner

  [[noreturn]] std::unique_ptr<LinearSolverPreconditioner>
  setHypreILUPreconditioner(Context&,
                            FiniteElementSpace<true>&,
                            const Parameters&) {
    reportUnsupportedParallelComputations();
  }  // end of setHypreILUPreconditioner

  [[noreturn]] std::unique_ptr<LinearSolverPreconditioner>
  setHypreParaSailsPreconditioner(Context&,
                                  FiniteElementSpace<true>&,
                                  const Parameters&) {
    reportUnsupportedParallelComputations();
  }  // end of setHypreParaSailsPreconditioner

#endif /* MFEM_USE_MPI */

  template <bool parallel>
  std::unique_ptr<LinearSolverPreconditioner> getLinearSolverPreconditioner(
      Context& ctx,
      FiniteElementSpace<parallel>& fespace,
      const Parameters& pr) {
    if (!checkParameters(ctx, pr,
                         std::vector<std::string>{"Name", "Options"})) {
      return {};
    }
    const auto oname = get<std::string>(ctx, pr, "Name");
    if (isInvalid(oname)) {
      return {};
    }
    if (*oname == "None") {
      if (contains(pr, "Options")) {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "no options expected for preconditioner '" +
            *oname + "'");
      }
      return {};
    } else if (*oname == "HypreBoomerAMG") {
      if constexpr (parallel) {
        const auto oparams =
            get_if<Parameters>(ctx, pr, "Options", Parameters{});
        if (isInvalid(oparams)) {
          return {};
        }
        return setHypreBoomerAMGPreconditioner(ctx, fespace, *oparams);
      } else {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "the 'HypreBoomerAMG' is only available in parallel");
      }
    } else if (*oname == "HypreEuclid") {
      if constexpr (parallel) {
        const auto oparams =
            get_if<Parameters>(ctx, pr, "Options", Parameters{});
        if (isInvalid(oparams)) {
          return {};
        }
        return setHypreEuclidPreconditioner(ctx, fespace, *oparams);
      } else {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "the 'HypreEuclid' is only available in parallel");
      }
    } else if (*oname == "HypreILU") {
      if constexpr (parallel) {
        const auto oparams =
            get_if<Parameters>(ctx, pr, "Options", Parameters{});
        if (isInvalid(oparams)) {
          return {};
        }
        return setHypreILUPreconditioner(ctx, fespace, *oparams);
      } else {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "the 'HypreILU' is only available in parallel");
      }
    } else if (*oname == "HypreParaSails") {
      if constexpr (parallel) {
        const auto oparams =
            get_if<Parameters>(ctx, pr, "Options", Parameters{});
        if (isInvalid(oparams)) {
          return {};
        }
        return setHypreParaSailsPreconditioner(ctx, fespace, *oparams);
      } else {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "the 'HypreParaSails' is only available in parallel");
      }
    } else if (*oname == "HypreDiagScale") {
      if constexpr (parallel) {
        const auto oparams =
            get_if<Parameters>(ctx, pr, "Options", Parameters{});
        if (isInvalid(oparams)) {
          return {};
        }
        return setHypreDiagScalePreconditioner(ctx, fespace, *oparams);
      } else {
        return ctx.registerErrorMessage(
            "setLinearSolverPreconditioner: "
            "the 'HypreDiagScale' is only available in parallel");
      }
    } else {
      return ctx.registerErrorMessage(
          "setLinearSolverPreconditioner: "
          "unsupported preconditioner '" +
          *oname + "'");
    }
    return {};
  }  // end of getLinearSolverPreconditioner

  template <bool parallel>
  static std::optional<std::unique_ptr<LinearSolverPreconditioner>>
  setLinearSolverParameters(Context& ctx,
                            mfem::IterativeSolver& s,
                            FiniteElementSpace<parallel>& fespace,
                            const Parameters& params) {
    const char* const Preconditioner = "Preconditioner";
    const char* const Krylov_Dimension = "KDim";
    const auto is_gmres_solver =
        (dynamic_cast<mfem::GMRESSolver*>(&s) != nullptr) ||
        (dynamic_cast<mfem::FGMRESSolver*>(&s) != nullptr);
    s.iterative_mode = false;
    auto allowed_parameters = getIterativeSolverParametersList();
    allowed_parameters.push_back(Preconditioner);
    if (is_gmres_solver) {
      allowed_parameters.push_back(Krylov_Dimension);
    }
    if (!checkParameters(ctx, params, allowed_parameters)) {
      return {};
    }
    const auto oparams =
        extract(ctx, params, getIterativeSolverParametersList());
    if (isInvalid(oparams)) {
      return {};
    }
    if (!setSolverParameters(ctx, s, *oparams)) {
      return {};
    }
    if ((is_gmres_solver) && (contains(params, Krylov_Dimension))) {
      const auto odim = get<int>(ctx, params, Krylov_Dimension);
      if (isInvalid(odim)) {
        return {};
      }
      if (*odim < 1) {
        std::ignore = ctx.registerErrorMessage(
            "invalid Krylov dimension (must be greater than one)");
        return {};
      }
      if (auto* const ptr = dynamic_cast<mfem::GMRESSolver*>(&s);
          ptr != nullptr) {
        ptr->SetKDim(*odim);
      }
      if (auto* const ptr = dynamic_cast<mfem::FGMRESSolver*>(&s);
          ptr != nullptr) {
        ptr->SetKDim(*odim);
      }
    }
    if (contains(params, Preconditioner)) {
      const auto opr = get<Parameters>(ctx, params, Preconditioner);
      if (isInvalid(opr)) {
        return {};
      }
      auto prec = getLinearSolverPreconditioner<parallel>(ctx, fespace, *opr);
      if (isInvalid(prec)) {
        return {};
      }
      s.SetPreconditioner(*prec);
      return prec;
    }
    return std::unique_ptr<LinearSolverPreconditioner>{};
  }  // end of setLinearSolverParameters

#ifdef MFEM_USE_MPI

  [[nodiscard]] static std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildHyprePCGSolverGenerator() {
    return [](Context& ctx, FiniteElementSpace<true>& fespace,
              const Parameters& params) -> LinearSolverHandler {
      using Problem = AbstractNonLinearEvolutionProblem;
      const char* const SolverTolerance = "Tolerance";
      const char* const Preconditioner = "Preconditioner";
      const auto allowed_parameters = std::vector<std::string>{
          Problem::SolverVerbosityLevel, SolverTolerance,
          Problem::SolverMaximumNumberOfIterations, Preconditioner};
      auto s = std::make_unique<mfem::HyprePCG>(fespace.GetComm());
      s->iterative_mode = false;
      if (!checkParameters(ctx, params, allowed_parameters)) {
        return {};
      }
      if (contains(params, Problem::SolverVerbosityLevel)) {
        const auto olvl = get<int>(ctx, params, Problem::SolverVerbosityLevel);
        if (isInvalid(olvl)) {
          return {};
        }
        s->SetPrintLevel(*olvl);
      }
      if (contains(params, SolverTolerance)) {
        const auto otol = get<double>(ctx, params, SolverTolerance);
        if (isInvalid(otol)) {
          return {};
        }
        s->SetTol(*otol);
      }
      if (contains(params, Problem::SolverMaximumNumberOfIterations)) {
        const auto oMaximumNumberOfIterations =
            get<int>(ctx, params, Problem::SolverMaximumNumberOfIterations);
        if (isInvalid(oMaximumNumberOfIterations)) {
          return {};
        }
        s->SetMaxIter(*oMaximumNumberOfIterations);
      }
      auto prec = std::unique_ptr<mfem::Solver>{};
      if (contains(params, Preconditioner)) {
        const auto oparams = get<Parameters>(ctx, params, Preconditioner);
        if (isInvalid(oparams)) {
          return {};
        }
        prec = getLinearSolverPreconditioner<true>(ctx, fespace, *oparams);
        if (isInvalid(prec)) {
          return {};
        }
        auto* const hypre_prec =
            dynamic_cast<mfem::HypreSolver* const>(prec.get());
        if (hypre_prec == nullptr) {
          return ctx.registerErrorMessage(
              "buildHyprePCGSolverGenerator: only Hypre preconditioners "
              "allowed with "
              "the HyprePCG linear solver");
        }
        s->SetPreconditioner(*hypre_prec);
      }
      return LinearSolverHandler{std::move(s), std::move(prec)};
    };
  }  // end of buildHyprePCGSolverGenerator

  [[nodiscard]] static std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildHypreGMRESSolverGenerator() {
    return [](Context& ctx, FiniteElementSpace<true>& fespace,
              const Parameters& params) -> LinearSolverHandler {
      using Problem = AbstractNonLinearEvolutionProblem;
      const char* const SolverTolerance = "Tolerance";
      const char* const Preconditioner = "Preconditioner";
      const char* const Krylov_Dimension = "KDim";
      const auto allowed_parameters = std::vector<std::string>{
          Problem::SolverVerbosityLevel, SolverTolerance,
          Problem::SolverMaximumNumberOfIterations, Preconditioner,
          Krylov_Dimension};
      auto s = std::make_unique<mfem::HypreGMRES>(fespace.GetComm());
      s->iterative_mode = false;
      if (!checkParameters(ctx, params, allowed_parameters)) {
        return {};
      }
      if (contains(params, Problem::SolverVerbosityLevel)) {
        const auto olvl = get<int>(ctx, params, Problem::SolverVerbosityLevel);
        if (isInvalid(olvl)) {
          return {};
        }
        s->SetPrintLevel(*olvl);
      }
      if (contains(params, Problem::SolverAbsoluteTolerance)) {
        const auto otol =
            get<double>(ctx, params, Problem::SolverAbsoluteTolerance);
        if (isInvalid(otol)) {
          return {};
        }
        s->SetAbsTol(*otol);
      }
      if (contains(params, SolverTolerance)) {
        const auto otol = get<double>(ctx, params, SolverTolerance);
        if (isInvalid(otol)) {
          return {};
        }
        s->SetTol(*otol);
      }
      if (contains(params, Krylov_Dimension)) {
        const auto odim = get<int>(ctx, params, Krylov_Dimension);
        if (isInvalid(odim)) {
          return {};
        }
        if (*odim < 1) {
          return ctx.registerErrorMessage(
              "invalid Krylov dimension (must be greater than one)");
        }
        s->SetKDim(*odim);
      }
      if (contains(params, Problem::SolverMaximumNumberOfIterations)) {
        const auto oMaximumNumberOfIterations =
            get<int>(ctx, params, Problem::SolverMaximumNumberOfIterations);
        if (isInvalid(oMaximumNumberOfIterations)) {
          return {};
        }
        s->SetMaxIter(*oMaximumNumberOfIterations);
      }
      auto prec = std::unique_ptr<mfem::Solver>{};
      if (contains(params, Preconditioner)) {
        const auto opr = get<Parameters>(ctx, params, Preconditioner);
        if (isInvalid(opr)) {
          return {};
        }
        prec = getLinearSolverPreconditioner<true>(ctx, fespace, *opr);
        if (isInvalid(prec)) {
          return {};
        }
        auto* const hypre_prec =
            dynamic_cast<mfem::HypreSolver* const>(prec.get());
        if (hypre_prec == nullptr) {
          return ctx.registerErrorMessage(
              "buildHypreGMRESSolverGenerator: only Hypre preconditioners "
              "allowed with "
              "the HypreGMRES linear solver");
        }
        s->SetPreconditioner(*hypre_prec);
      }
      return LinearSolverHandler{std::move(s), std::move(prec)};
    };
  }  // end of buildHypreGMRESSolverGenerator

  [[nodiscard]] static std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>& p, const Parameters&)>
  buildHypreFGMRESSolverGenerator() {
    return [](Context& ctx, FiniteElementSpace<true>& fespace,
              const Parameters& params) -> LinearSolverHandler {
      using Problem = AbstractNonLinearEvolutionProblem;
      const char* const SolverTolerance = "Tolerance";
      const char* const Preconditioner = "Preconditioner";
      const char* const Krylov_Dimension = "KDim";
      const auto allowed_parameters = std::vector<std::string>{
          Problem::SolverVerbosityLevel, SolverTolerance,
          Problem::SolverMaximumNumberOfIterations, Preconditioner,
          Krylov_Dimension};
      auto s = std::make_unique<mfem::HypreFGMRES>(fespace.GetComm());
      s->iterative_mode = false;
      if (!checkParameters(ctx, params, allowed_parameters)) {
        return {};
      }
      if (contains(params, Problem::SolverVerbosityLevel)) {
        const auto olvl = get<int>(ctx, params, Problem::SolverVerbosityLevel);
        if (isInvalid(olvl)) {
          return {};
        }
        s->SetPrintLevel(*olvl);
      }
      if (contains(params, Problem::SolverAbsoluteTolerance)) {
        const auto otol =
            get<double>(ctx, params, Problem::SolverAbsoluteTolerance);
        if (isInvalid(otol)) {
          return {};
        }
        s->SetTol(*otol);
      }
      if (contains(params, SolverTolerance)) {
        const auto otol = get<double>(ctx, params, SolverTolerance);
        if (isInvalid(otol)) {
          return {};
        }
        s->SetTol(*otol);
      }
      if (contains(params, Krylov_Dimension)) {
        const auto odim = get<int>(ctx, params, Krylov_Dimension);
        if (isInvalid(odim)) {
          return {};
        }
        s->SetKDim(*odim);
      }
      if (contains(params, Problem::SolverMaximumNumberOfIterations)) {
        const auto oMaximumNumberOfIterations =
            get<int>(ctx, params, Problem::SolverMaximumNumberOfIterations);
        if (isInvalid(oMaximumNumberOfIterations)) {
          return {};
        }
        s->SetMaxIter(*oMaximumNumberOfIterations);
      }
      auto prec = std::unique_ptr<mfem::Solver>{};
      if (contains(params, Preconditioner)) {
        const auto opr = get<Parameters>(ctx, params, Preconditioner);
        if (isInvalid(opr)) {
          return {};
        }
        prec = getLinearSolverPreconditioner<true>(ctx, fespace, *opr);
        if (isInvalid(prec)) {
          return {};
        }
        auto* const hypre_prec =
            dynamic_cast<mfem::HypreSolver* const>(prec.get());
        if (hypre_prec == nullptr) {
          return ctx.registerErrorMessage(
              "buildHypreFGMRESSolverGenerator: only Hypre preconditioners "
              "allowed with "
              "the HypreFGMRES linear solver");
        }
        s->SetPreconditioner(*hypre_prec);
      }
      return LinearSolverHandler{std::move(s), std::move(prec)};
    };
  }  // end of buildHypreFGMRESSolverGenerator

#else

  std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildHyprePCGSolverGenerator();

  std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildHypreGMRESSolverGenerator();

  std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildHypreFGMRESSolverGenerator();

#endif

  template <bool parallel, typename LinearSolverType>
  std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<parallel>&, const Parameters&)>
  buildIterativeSolverGenerator() {
    if constexpr (parallel) {
#ifdef MFEM_USE_MPI
      return [](Context& ctx, FiniteElementSpace<true>& fespace,
                const Parameters& params) {
        auto s = std::make_unique<LinearSolverType>(fespace.GetComm());
        auto oprec = setLinearSolverParameters<true>(ctx, *s, fespace, params);
        if (isInvalid(oprec)) {
          return LinearSolverHandler{};
        }
        return LinearSolverHandler{std::move(s), std::move(*oprec)};
      };
#else  /* MFEM_USE_MPI */
      return {};
#endif /* MFEM_USE_MPI */
    } else {
      return [](Context& ctx, FiniteElementSpace<false>& fespace,
                const Parameters& params) {
        auto s = std::make_unique<LinearSolverType>();
        auto oprec = setLinearSolverParameters<false>(ctx, *s, fespace, params);
        if (isInvalid(oprec)) {
          return LinearSolverHandler{};
        }
        return LinearSolverHandler{std::move(s), std::move(*oprec)};
      };
    }
  }  // end of buildIterativeSolverGenerator

#ifdef MFEM_USE_MUMPS

  [[nodiscard]] static std::function<LinearSolverHandler(
      Context&, FiniteElementSpace<true>&, const Parameters&)>
  buildMUMPSSolverGenerator() {
    return [](Context& ctx, FiniteElementSpace<true>& fespace,
              const Parameters& params) -> LinearSolverHandler {
      if (!checkParameters(
              ctx, params,
              std::vector<std::string>{"Symmetric", "PositiveDefinite"})) {
        return {};
      }
      auto s = std::make_unique<mfem::MUMPSSolver>(fespace.GetComm());
      const auto osymmetric = get_if<bool>(ctx, params, "Symmetric", false);
      if (isInvalid(osymmetric)) {
        return {};
      }
      const auto opositive_definite =
          get_if<bool>(ctx, params, "PositiveDefinite", false);
      if (isInvalid(opositive_definite)) {
        return {};
      }
      {
        const auto comm = fespace.GetComm();
        const auto nb_mpi_processes = getMPISize(comm);
        const auto is_main_process = isMPIMainProcess(comm);
        const char* const omp_num_threads = std::getenv("OMP_NUM_THREADS");
        if (omp_num_threads != nullptr && nb_mpi_processes > 1 &&
            is_main_process) {
          char* end = nullptr;
          const long nb_omp_threads = std::strtol(omp_num_threads, &end, 10);
          if (end != omp_num_threads && nb_omp_threads > 1) {
            ctx.warning("The MUMPS solver is used with ", nb_mpi_processes,
                        " MPI processes and OMP_NUM_THREADS=", nb_omp_threads,
                        ". Using the MUMPS solver with more than one MPI "
                        "process and OMP_NUM_THREADS greater than 1 may lead "
                        "to an oversubscription of the computational "
                        "resources. Consider setting OMP_NUM_THREADS to 1.");
          }
        }
      }
      s->SetPrintLevel(1);
      if (*osymmetric) {
        if (*opositive_definite) {
          s->SetMatrixSymType(
              mfem::MUMPSSolver::MatType::SYMMETRIC_POSITIVE_DEFINITE);
        } else {
          s->SetMatrixSymType(mfem::MUMPSSolver::MatType::SYMMETRIC_INDEFINITE);
        }
      } else {
        s->SetMatrixSymType(mfem::MUMPSSolver::MatType::UNSYMMETRIC);
      }
      return LinearSolverHandler{std::move(s),
                                 std::unique_ptr<LinearSolverPreconditioner>{}};
    };
  }  // end of builMUMPSGenerator

#endif /* MFEM_USE_MUMPS */

  template <bool parallel>
  static void declareDefaultSolvers(LinearSolverFactory<parallel>& f) {
    auto ctx = Context{};
    auto check = [&ctx](const bool b) {
      if (!b) {
        auto eh = mgis::ContractViolationHandler{};
        eh.registerErrorMessage(ctx.getErrorMessage().c_str());
      }
    };
    check(f.add(ctx, "CGSolver",
                buildIterativeSolverGenerator<parallel, mfem::CGSolver>()));
    check(f.add(ctx, "GMRESSolver",
                buildIterativeSolverGenerator<parallel, mfem::GMRESSolver>()));
    check(
        f.add(ctx, "BiCGSTABSolver",
              buildIterativeSolverGenerator<parallel, mfem::BiCGSTABSolver>()));
    check(f.add(ctx, "MINRESSolver",
                buildIterativeSolverGenerator<parallel, mfem::MINRESSolver>()));
    check(f.add(ctx, "SLISolver",
                buildIterativeSolverGenerator<parallel, mfem::SLISolver>()));
    if constexpr (parallel) {
#ifdef MFEM_USE_MUMPS
      check(f.add(ctx, "MUMPSSolver", buildMUMPSSolverGenerator()));
#endif
      check(f.add(ctx, "HyprePCG", buildHyprePCGSolverGenerator()));
      check(f.add(ctx, "HypreGMRES", buildHypreGMRESSolverGenerator()));
      check(f.add(ctx, "HypreFGMRES", buildHypreFGMRESSolverGenerator()));
    }
    if constexpr (!parallel) {
#ifdef MFEM_USE_SUITESPARSE
      check(f.add(ctx, "UMFPackSolver",
                  [](Context&, FiniteElementSpace<false>&, const Parameters&) {
                    auto s = std::make_unique<mfem::UMFPackSolver>();
                    // partial pivoting. With the default threshold, 0.1, the
                    // factors of the unsymmetric systems of the contacts with
                    // friction enforced by Lagrange multipliers grow
                    // exponentially with the number of nodes in contact, and
                    // the solution is wrong without any error being reported
                    s->Control[UMFPACK_PIVOT_TOLERANCE] = 1;
                    return LinearSolverHandler{
                        std::move(s),
                        std::unique_ptr<LinearSolverPreconditioner>{}};
                  }));
#endif
    }
  }  // end of declareDefaultSolvers

#ifdef MFEM_USE_MPI

  LinearSolverFactory<true>& LinearSolverFactory<true>::getFactory() {
    static LinearSolverFactory<true> factory;
    return factory;
  }  // end of getFactory

  bool LinearSolverFactory<true>::add(Context& ctx,
                                      std::string_view n,
                                      Generator g) noexcept {
    const auto pg = this->generators.find(n);
    if (pg != this->generators.end()) {
      auto msg = std::string{"LinearSolverFactory<true>::add: "};
      msg += "a linear solver called '";
      msg += n;
      msg += "' has already been declared";
      return ctx.registerErrorMessage(msg);
    }
    this->generators.insert({std::string(n), std::move(g)});
    return true;
  }  // end of add

  LinearSolverHandler LinearSolverFactory<true>::generateRaw(
      Context& ctx,
      std::string_view n,
      FiniteElementSpace<true>& fespace,
      const Parameters& params) const {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      std::string msg("LinearSolverFactory<true>::generate: ");
      msg += "no linear solver called '";
      msg += n;
      msg += "' declared. Here is the list of available linear solvers:";
      for (const auto& g : this->generators) {
        msg += " " + g.first;
      }
      return ctx.registerErrorMessage(msg);
    }
    const auto& g = pg->second;
    LinearSolverHandler s;
    try {
      s = g(ctx, fespace, params);
    } catch (std::exception& e) {
      std::string msg("LinearSolverFactory<true>::generate: ");
      msg += "error while generating linear solver '";
      msg += n;
      msg += "'\n";
      msg += e.what();
      return ctx.registerErrorMessage(msg);
    }
    return s;
  }  // end of generate

  LinearSolverHandler LinearSolverFactory<true>::generate(
      Context& ctx,
      std::string_view n,
      FiniteElementSpace<true>& fespace,
      const Parameters& params) const {
    auto s = this->generateRaw(ctx, n, fespace, params);
    if (isInvalid(s)) {
      return s;
    }
    // the Krylov solvers of hypre allocate their internal workspace at the
    // first setup and never resize it, hence reusing them across systems of
    // different sizes reads and writes out of bounds and corrupts the heap,
    // see issue #610. They are therefore wrapped in a RebuildingLinearSolver,
    // which rebuilds the linear solver and its preconditioner by running the
    // recipe below whenever the size of the system changes: the recipe runs
    // the generator again, so every setup step of the linear solver and of its
    // preconditioner is preserved
    if (dynamic_cast<mfem::HypreSolver*>(s.linear_solver.get()) != nullptr) {
      auto name = std::string(n);
      auto recipe = [this, name, params,
                     &fespace](Context& c) -> LinearSolverHandler {
        return this->generateRaw(c, name, fespace, params);
      };
      auto wrapper = std::make_unique<RebuildingLinearSolver>(
          std::move(recipe), std::move(s));
      return LinearSolverHandler{std::move(wrapper), {}};
    }
    return s;
  }  // end of generate

  LinearSolverFactory<true>::LinearSolverFactory() {
    declareDefaultSolvers(*this);
  }  // end of LinearSolverFactory

  LinearSolverFactory<true>::~LinearSolverFactory() = default;

#endif /* MFEM_USE_MPI */

  LinearSolverFactory<false>& LinearSolverFactory<false>::getFactory() {
    static LinearSolverFactory<false> factory;
    return factory;
  }  // end of getFactory

  bool LinearSolverFactory<false>::add(Context& ctx,
                                       std::string_view n,
                                       Generator g) noexcept {
    const auto pg = this->generators.find(n);
    if (pg != this->generators.end()) {
      auto msg = std::string{"LinearSolverFactory<false>::add: "};
      msg += "a linear solver called '";
      msg += n;
      msg += "' has already been declared";
      return ctx.registerErrorMessage(msg);
    }
    this->generators.insert({std::string(n), std::move(g)});
    return true;
  }  // end of add

  LinearSolverHandler LinearSolverFactory<false>::generate(
      Context& ctx,
      std::string_view n,
      FiniteElementSpace<false>& fespace,
      const Parameters& params) const {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      std::string msg("LinearSolverFactory<false>::generate: ");
      msg += "no linear solver called '";
      msg += n;
      msg += "' declared. Here is the list of available linear solvers:";
      for (const auto& g : this->generators) {
        msg += " " + g.first;
      }
      return ctx.registerErrorMessage(msg);
    }
    const auto& g = pg->second;
    LinearSolverHandler s;
    try {
      s = g(ctx, fespace, params);
    } catch (std::exception& e) {
      std::string msg("LinearSolverFactory<false>::generate: ");
      msg += "error while generating linear solver '";
      msg += n;
      msg += "'\n";
      msg += e.what();
      return ctx.registerErrorMessage(msg);
    }
    return s;
  }  // end of generate

  LinearSolverFactory<false>::LinearSolverFactory() {
    declareDefaultSolvers(*this);
  }  // end of LinearSolverFactory

  LinearSolverFactory<false>::~LinearSolverFactory() = default;

}  // end of namespace mfem_mgis
