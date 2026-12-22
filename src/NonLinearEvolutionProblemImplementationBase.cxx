/*!
 * \file   src/NonLinearEvolutionProblemImplementationBase.cxx
 * \brief  This file implements the
 * `NonLinearEvolutionProblemImplementationBase` class
 * \author Thomas Helfer
 * \date   11/12/2020
 */

#include <algorithm>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MultiMaterialNonLinearIntegrator.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"

namespace mfem_mgis {

  const char* const NonLinearEvolutionProblemImplementationBase::
      UseMultiMaterialNonLinearIntegrator =
          "UseMultiMaterialNonLinearIntegrator";
  const char* const
      NonLinearEvolutionProblemImplementationBase::NonLinearSolver =
          "NonLinearSolver";

  std::vector<std::string>
  NonLinearEvolutionProblemImplementationBase::getParametersList() {
    return {NonLinearEvolutionProblemImplementationBase::
                UseMultiMaterialNonLinearIntegrator,
            NonLinearEvolutionProblemImplementationBase::NonLinearSolver};
  }  // end of getParametersList

  [[nodiscard]] static MultiMaterialNonLinearIntegrator*
  buildMultiMaterialNonLinearIntegrator(attributes::Throwing,
                                        const FiniteElementDiscretization& fed,
                                        const Hypothesis h,
                                        const Parameters& p) {
    const auto* const n = NonLinearEvolutionProblemImplementationBase::
        UseMultiMaterialNonLinearIntegrator;
    if (!get_if<bool>(throwing, p, n, true)) {
      return nullptr;
    }
    return new MultiMaterialNonLinearIntegrator(fed, h);
  }  // end of buildMultiMaterialNonLinearIntegrator

  NonLinearEvolutionProblemImplementationBase::
      NonLinearEvolutionProblemImplementationBase(
          Context&,
          const FiniteElementDiscretization& fed,
          const Hypothesis h,
          const Parameters& p)
      : fe_discretization(fed),
        u0(getTrueVSize(fed)),
        u1(getTrueVSize(fed)),
        mgis_integrator(
            buildMultiMaterialNonLinearIntegrator(throwing, fed, h, p)),
        hypothesis(h) {
    this->u0 = real{0};
    this->u1 = real{0};
  }  // end of NonLinearEvolutionProblemImplementationBase

  FiniteElementDiscretization
  NonLinearEvolutionProblemImplementationBase::getFiniteElementDiscretization()
      const noexcept {
    return this->fe_discretization;
  }  // end of getFiniteElementDiscretization

  mfem::Vector& NonLinearEvolutionProblemImplementationBase::getUnknowns(
      const TimeStepStage ts) noexcept {
    if (ts == bts) {
      return this->u0;
    }
    return this->u1;
  }  // end of getUnknowns

  const mfem::Vector& NonLinearEvolutionProblemImplementationBase::getUnknowns(
      const TimeStepStage ts) const noexcept {
    if (ts == bts) {
      return this->u0;
    }
    return this->u1;
  }  // end of getUnknowns

  bool NonLinearEvolutionProblemImplementationBase::revert(Context&) noexcept {
    this->u1 = this->u0;
    this->hasStiffnessOperatorsBeenComputed = false;
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->revert();
    }
    return true;
  }  // end of revert

  bool NonLinearEvolutionProblemImplementationBase::update(Context&) noexcept {
    this->u0 = this->u1;
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->update();
    }
    return true;
  }  // end of update

  [[nodiscard]] static bool checkMultiMaterialSupportEnabled(
      Context& ctx,
      const char* const n,
      const MultiMaterialNonLinearIntegrator* const p) {
    if (p == nullptr) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::" + std::string{n} +
          ": multi material support has been disabled");
    }
    return true;
  }  // end of checkMultiMaterialSupportEnabled

  static void checkMultiMaterialSupportEnabled(
      attributes::Throwing,
      const char* const n,
      const MultiMaterialNonLinearIntegrator* const p) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    checkMultiMaterialSupportEnabled(ctx, n, p) | or_raise;
  }  // end of checkMultiMaterialSupportEnabled

  bool NonLinearEvolutionProblemImplementationBase::setMaterialsNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->getFiniteElementDiscretization().setMaterialsNames(ctx, ids);
  }  // end of setMaterialsNames

  bool NonLinearEvolutionProblemImplementationBase::setBoundariesNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->getFiniteElementDiscretization().setBoundariesNames(ctx, ids);
  }  // end of setBoundariesNames

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getMaterialIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getMaterialIdentifier(ctx, p);
  }  // end of getMaterialIdentifier

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getBoundaryIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getBoundaryIdentifier(ctx, p);
  }  // end of getBoundaryIdentifier

  std::optional<std::vector<size_type>>
  NonLinearEvolutionProblemImplementationBase::getMaterialsIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getMaterialsIdentifiers(ctx,
                                                                          p);
  }  // end of getMaterialsIdentifiers

  std::optional<std::vector<size_type>>
  NonLinearEvolutionProblemImplementationBase::getBoundariesIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->getFiniteElementDiscretization().getBoundariesIdentifiers(ctx,
                                                                           p);
  }  // end of getBoundariesIdentifiers

  std::vector<size_type>
  NonLinearEvolutionProblemImplementationBase::getAssignedMaterialsIdentifiers()
      const noexcept {
    if (this->mgis_integrator == nullptr) {
      return {};
    }
    return this->mgis_integrator->getAssignedMaterialsIdentifiers();
  }  // end of getAssignedMaterialsIdentifiers

  std::optional<std::vector<BehaviourIntegratorIdentifier>>
  NonLinearEvolutionProblemImplementationBase::addBehaviourIntegrator(
      Context& ctx,
      const std::string& n,
      const Parameter& m,
      const std::string& l,
      const std::string& b) noexcept {
    return this->addBehaviourIntegrator(ctx, n, m, l, b, {});
  }  // end of addBehaviourIntegrator

  std::optional<std::vector<BehaviourIntegratorIdentifier>>
  NonLinearEvolutionProblemImplementationBase::addBehaviourIntegrator(
      Context& ctx,
      const std::string& n,
      const Parameter& m,
      const std::string& l,
      const std::string& b,
      const Parameters& params) noexcept {
    if (!checkMultiMaterialSupportEnabled(ctx, "addBehaviourIntegrator",
                                          this->mgis_integrator)) {
      return {};
    }
    const auto omids = this->getMaterialsIdentifiers(ctx, m);
    if (isInvalid(omids)) {
      return {};
    }
    auto obis = std::vector<BehaviourIntegratorIdentifier>{};
    obis.reserve(omids->size());
    for (const auto& mid : *omids) {
      const auto obid = this->mgis_integrator->addBehaviourIntegrator(
          ctx, n, mid, l, b, params);
      if (isInvalid(obid)) {
        return {};
      }
      obis.push_back({mid, *obid});
    }
    return obis;
  }  // end of addBehaviourIntegrator

  std::optional<std::vector<BehaviourIntegratorIdentifier>>
  NonLinearEvolutionProblemImplementationBase::addBehaviourIntegrator(
      Context& ctx, const std::string& n, const Parameters& params) noexcept {
    // the `Material`, `Library` and `Behaviour` parameters are consumed by
    // this method; any other parameter is passed to the behaviour integrator,
    // where the integrator factory checks it
    const auto osubparams =
        extract(ctx, params, {"Material", "Library", "Behaviour"});
    if (isInvalid(osubparams)) {
      return {};
    }
    const auto validator =
        ParametersValidator{}
            .add<int, std::string, std::vector<Parameter>>(
                "Material",
                "material the behaviour integrator is assigned to, described "
                "by its identifier or by its name",
                {.required = true})
            .add<std::string>("Library",
                              "name of the library holding the behaviour",
                              {.required = true})
            .add<std::string>("Behaviour", "name of the behaviour",
                              {.required = true});
    if (!validator.validate(ctx, *osubparams)) {
      return {};
    }
    const auto om = mfem_mgis::get(ctx, *osubparams, "Material");
    const auto ol = mfem_mgis::get<std::string>(ctx, *osubparams, "Library");
    const auto ob = mfem_mgis::get<std::string>(ctx, *osubparams, "Behaviour");
    if (isInvalid(om) || isInvalid(ol) || isInvalid(ob)) {
      return {};
    }
    return this->addBehaviourIntegrator(
        ctx, n, *om, *ol, *ob,
        remove(params, {"Material", "Library", "Behaviour"}));
  }  // end of addBehaviourIntegrator

  OptionalReference<const Material>
  NonLinearEvolutionProblemImplementationBase::getMaterial(
      Context& ctx, const Parameter& m, const size_type b) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getMaterial(ctx, *om, b);
  }  // end of getMaterial

  OptionalReference<Material>
  NonLinearEvolutionProblemImplementationBase::getMaterial(
      Context& ctx, const Parameter& m, const size_type b) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getMaterial(ctx, *om, b);
  }  // end of getMaterial

  std::optional<size_type>
  NonLinearEvolutionProblemImplementationBase::getNumberOfBehaviourIntegrators(
      Context& ctx, const Parameter& m) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getNumberOfBehaviourIntegrators(ctx, *om);
  }  // end of getNumberOfBehaviourIntegrators

  OptionalReference<const AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const Parameter& m, const size_type b) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, *om, b);
  }  // end of getBehaviourIntegrator

  OptionalReference<AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const Parameter& m, const size_type b) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    const auto om = this->getMaterialIdentifier(ctx, m);
    if (isInvalid(om)) {
      return {};
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, *om, b);
  }  // end of getBehaviourIntegrator

  OptionalReference<const AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const BehaviourIntegratorIdentifier& obi) const noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, obi.material,
                                                         obi.id);
  }  // end of getBehaviourIntegrator

  OptionalReference<AbstractBehaviourIntegrator>
  NonLinearEvolutionProblemImplementationBase::getBehaviourIntegrator(
      Context& ctx, const BehaviourIntegratorIdentifier& obi) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "support for mgis integrator has been disabled");
    }
    return this->mgis_integrator->getBehaviourIntegrator(ctx, obi.material,
                                                         obi.id);
  }  // end of getBehaviourIntegrator

  void NonLinearEvolutionProblemImplementationBase::setTimeIncrement(
      const real dt) {
    if (this->mgis_integrator != nullptr) {
      this->mgis_integrator->setTimeIncrement(dt);
    }
  }  // end of setTimeIncrement

  void NonLinearEvolutionProblemImplementationBase::setMacroscopicGradients(
      const std::vector<real>& g) {
    checkMultiMaterialSupportEnabled(throwing, "setMacroscopicGradients",
                                     this->mgis_integrator);
    this->mgis_integrator->setMacroscopicGradients(g);
  }  // end of setMacroscopicGradients

  bool NonLinearEvolutionProblemImplementationBase::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
#ifdef MFEM_USE_PETSC
    if (usePETSc()) {
      return mfem_mgis::setSolverParameters(ctx, *(this->petsc_solver), params);
    }
    return this->solver->setSolverParameters(ctx, params);
#else  /* MFEM_USE_PETSC */
    return this->solver->setSolverParameters(ctx, params);
#endif /* MFEM_USE_PETSC */
  }    // end of setSolverParameters

  std::vector<size_type>
  NonLinearEvolutionProblemImplementationBase::getEssentialDegreesOfFreedom()
      const {
    auto all_dofs = std::vector<mfem_mgis::size_type>{};
    for (const auto& bc : this->dirichlet_boundary_conditions) {
      auto dofs = bc->getHandledDegreesOfFreedom();
      all_dofs.insert(all_dofs.end(), dofs.begin(), dofs.end());
    }
    return all_dofs;
  }  // end of getEssentialDegreesOfFreedom

  [[nodiscard]] const std::vector<
      std::unique_ptr<AbstractDirichletBoundaryCondition>>&
  NonLinearEvolutionProblemImplementationBase::getDirichletBoundaryConditions()
      const noexcept {
    return this->dirichlet_boundary_conditions;
  }  // end of getDirichletBoundaryConditions

  /*!
   * \return the degrees of freedom involved in a multi-point constraint. For
   * unilateral constraints, the candidate rows are considered, since the
   * exposed rows may grow up to the full candidate set. In parallel
   * computations, a process may only be involved through the coarse row
   * \param[in] c: constraint
   */
  static std::set<size_type> getInvolvedDegreesOfFreedom(
      const AbstractConstraint& c) {
    auto dofs = std::set<size_type>{};
    const auto insert_columns = [&dofs](const mfem::SparseMatrix& m) {
      for (int r = 0; r != m.Height(); ++r) {
        dofs.insert(m.GetRowColumns(r), m.GetRowColumns(r) + m.RowSize(r));
      }
    };
    const auto* const candidates = c.getCandidateConstraintMatrix();
    insert_columns(candidates != nullptr ? *candidates
                                         : c.getConstraintMatrix());
    if (const auto* const row = c.getCoarseRow(); row != nullptr) {
      insert_columns(*row);
    }
    return dofs;
  }  // end of getInvolvedDegreesOfFreedom

  bool NonLinearEvolutionProblemImplementationBase::addBoundaryCondition(
      Context& ctx, std::unique_ptr<AbstractConstraint> c) noexcept {
    if (c.get() == nullptr) {
      return ctx.registerErrorMessage("invalid multi-point constraint");
    }
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "addBoundaryCondition: multi-point constraints are not supported "
          "when "
          "PETSc is used");
    }
    // the degrees of freedom must not be handled by another multi-point
    // constraint or by an essential boundary condition, see
    // checkDofsAreNotShared
    const auto involved_dofs = getInvolvedDegreesOfFreedom(*c);
    const auto new_dofs =
        std::vector<size_type>{involved_dofs.begin(), involved_dofs.end()};
    if (!this->checkDofsAreNotShared(ctx, new_dofs, c.get())) {
      return false;
    }
    this->constraints.push_back(std::move(c));
    return true;
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementationBase::addBoundaryCondition(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    // checking whether the user is talking about a multi-point constraint or
    // about a boundary condition: the names are looked up in the
    // `ConstraintFactory` and in the `BoundaryConditionFactory`
    if (ConstraintFactory::get().contains(n)) {
      auto c =
          ConstraintFactory::get().generate(ctx, n, this->fe_discretization, p);
      if (isInvalid(c)) {
        return false;
      }
      return this->addBoundaryCondition(ctx, std::move(c));
    }
    if (BoundaryConditionFactory::get().contains(n)) {
      return BoundaryConditionFactory::get().generate(ctx, n, *this, p);
    }
    return ctx.registerErrorMessage(
        "addBoundaryCondition: no boundary condition or multi-point "
        "constraint named '" +
        std::string{n} + "' declared");
  }  // end of addBoundaryCondition

  bool NonLinearEvolutionProblemImplementationBase::checkDofsAreNotShared(
      Context& ctx,
      const std::vector<size_type>& dofs,
      const AbstractConstraint* const new_constraint) const noexcept {
    // the elimination strategy used by ConstrainedNewtonSolver requires that
    // the blocks of constraints do not share degrees of freedom, and a degree
    // of freedom handled by an essential boundary condition cannot be slaved
    // by a multi-point constraint. In parallel computations, the result of the
    // check must be the same on all the processes, else the computation would
    // be desynchronized
    const auto& fed = this->getFiniteElementDiscretization();
    const std::set<size_type> new_dofs{dofs.begin(), dofs.end()};
    auto shared_dof = std::optional<size_type>{};
    // essential boundary conditions
    if ((new_constraint != nullptr) && (!new_constraint->isUnilateral())) {
      for (const auto d : this->getEssentialDegreesOfFreedom()) {
        if (new_dofs.contains(d)) {
          shared_dof = d;
          break;
        }
      }
    }
    // multi-point constraints
    for (const auto& c : this->constraints) {
      if ((new_constraint == nullptr) && (c->isUnilateral())) {
        continue;
      }
      for (const auto col : getInvolvedDegreesOfFreedom(*c)) {
        if (new_dofs.contains(col)) {
          shared_dof = col;
          break;
        }
      }
      if (shared_dof) {
        break;
      }
    }
    const auto ok = isTrueOnAllProcesses(fed, !shared_dof);
    if (!ok) {
      auto msg = std::string{
          "addBoundaryCondition: a degree of freedom involved in a "
          "multi-point constraint must not be handled by another multi-point "
          "constraint or by an essential boundary condition"};
      if (shared_dof) {
        msg += " (degree of freedom " + std::to_string(*shared_dof) + ")";
      } else {
        msg += " on one of the MPI processes";
      }
      return ctx.registerErrorMessage(msg);
    }
    return true;
  }  // end of checkDofsAreNotShared

  bool NonLinearEvolutionProblemImplementationBase::getConstraintMultipliers(
      Context& ctx, mfem::Vector& lambda) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "getConstraintMultipliers: multi-point constraints are not "
          "supported when PETSc is used");
    }
    auto* cns = dynamic_cast<ConstrainedNewtonSolver*>(this->solver.get());
    if (cns == nullptr) {
      return ctx.registerErrorMessage(
          "getConstraintMultipliers: the Lagrange multipliers of the "
          "multi-point constraints are only available when the constraints "
          "are enforced by the ConstrainedNewtonSolver nonlinear solver");
    }
    return cns->getLagrangeMultipliers(ctx, lambda);
  }  // end of getConstraintMultipliers

  const std::vector<std::unique_ptr<AbstractConstraint>>&
  NonLinearEvolutionProblemImplementationBase::getConstraints() const noexcept {
    return this->constraints;
  }  // end of getConstraints

  bool NonLinearEvolutionProblemImplementationBase::addLoadingEvolution(
      Context& ctx, std::string_view n, const Parameters& p) noexcept {
    return LoadingEvolutionManager::add(ctx, n, p);
  }  // end of addLoadingEvolution

  bool NonLinearEvolutionProblemImplementationBase::addLoadingEvolution(
      Context& ctx,
      std::string_view n,
      std::shared_ptr<AbstractLoadingEvolution> loading) noexcept {
    return LoadingEvolutionManager::add(ctx, n, std::move(loading));
  }  // end of addLoadingEvolution

  bool NonLinearEvolutionProblemImplementationBase::containsLoadingEvolution(
      std::string_view n) const noexcept {
    return LoadingEvolutionManager::contains(n);
  }  // end of containsLoadingEvolution

  std::shared_ptr<AbstractLoadingEvolution>
  NonLinearEvolutionProblemImplementationBase::getLoadingEvolution(
      Context& ctx, std::string_view n) const noexcept {
    return LoadingEvolutionManager::get(ctx, n);
  }  // end of getLoadingEvolution

  LoadingEvolutionManager& NonLinearEvolutionProblemImplementationBase::
      getLoadingEvolutionManager() noexcept {
    return *this;
  }  // end of getLoadingEvolutionManager

  const LoadingEvolutionManager&
  NonLinearEvolutionProblemImplementationBase::getLoadingEvolutionManager()
      const noexcept {
    return *this;
  }  // end of getLoadingEvolutionManager

  const std::vector<std::unique_ptr<AbstractBoundaryCondition>>&
  NonLinearEvolutionProblemImplementationBase::getBoundaryConditions()
      const noexcept {
    return this->boundary_conditions;
  }  // end of getBoundaryConditions

  bool NonLinearEvolutionProblemImplementationBase::setup(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEPIB::setup");
    this->setTimeIncrement(dt);
    const auto success = [this, &ctx, t, dt] {
      // multi-point constraints are enforced only by the
      // ConstrainedNewtonSolver nonlinear solver
      if (!this->constraints.empty() && dynamic_cast<ConstrainedNewtonSolver*>(
                                            this->solver.get()) == nullptr) {
        std::ignore = ctx.registerErrorMessage(
            "setup: multi-point constraints are enforced only by the "
            "ConstrainedNewtonSolver nonlinear solver");
        return false;
      }
      // the solvers of hypre do not inherit from `mfem::IterativeSolver`
      const bool main_linear_solver_is_iterative =
          this->linear_solver != nullptr &&
          getNumberOfIterationsAtConvergence(*(this->linear_solver))
              .has_value();
      const auto is_elimination_used =
          std::any_of(this->constraints.begin(), this->constraints.end(),
                      [](const auto& c) noexcept {
                        return c->getStrategy() == Strategy::Elimination;
                      });
      if (is_elimination_used && main_linear_solver_is_iterative &&
          this->elimination_linear_solver == nullptr) {
        std::ignore = ctx.registerErrorMessage(
            "setup: the linear solver used for the elimination of the "
            "multi-point constraints must be provided when the main linear "
            "solver is iterative");
        return false;
      }
      if (this->initialization_phase) {
        if (!this->dirichlet_boundary_conditions.empty()) {
          this->markDegreesOfFreedomHandledByDirichletBoundaryConditions(
              this->getEssentialDegreesOfFreedom());
        }
      }
      this->initialization_phase = false;
      // a boundary condition may fail on some processes only, e.g. if its
      // degrees of freedom are handled by one process
      const auto imposed_values_success = std::all_of(
          this->dirichlet_boundary_conditions.begin(),
          this->dirichlet_boundary_conditions.end(),
          [this, &ctx, t, dt](const auto& bc) {
            return bc->updateImposedValues(ctx, this->u1, t + dt);
          });
      if (!isTrueOnAllProcesses(this->fe_discretization,
                                imposed_values_success)) {
        return false;
      }
      for (const auto& c : this->constraints) {
        if (!c->updateConstraintValue(ctx, t + dt)) {
          return false;
        }
      }
      for (const auto& bc : this->boundary_conditions) {
        if (!bc->setup(ctx, t, dt)) {
          return false;
        }
      }
      if (this->mgis_integrator != nullptr) {
        if (!this->mgis_integrator->setup(ctx, t, dt)) {
          return false;
        }
      }
      return true;
    }();
    // the additional convergence criteria are only supported by the built-in
    // non linear solvers and are therefore skipped when PETSc is used
    if (!usePETSc()) {
      this->getSolver().processAdditionalConvergenceCriterionPrepareStep(ctx);
    }
    return isTrueOnAllProcesses(this->fe_discretization, success);
  }  // end of setup

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx, std::unique_ptr<LinearSolver> s) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::updateLinearSolver: "
          "call to this method is meaningless if PETSc is used");
    }
    if (s.get() == nullptr) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->linear_solver_preconditioner.reset();
    this->linear_solver = std::move(s);
    this->solver->setLinearSolver(*(this->linear_solver));
    return true;
  }  // end of updateLinearSolver

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx,
      std::unique_ptr<LinearSolver> s,
      std::unique_ptr<LinearSolverPreconditioner> p) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::updateLinearSolver: "
          "call to this method is meaningless if PETSc is used");
    }
    if (p.get() != nullptr) {
      auto* const isolver = dynamic_cast<IterativeSolver*>(s.get());
      if (isolver != nullptr) {
        isolver->SetPreconditioner(*p);
      }
      if (isInvalid(this->updateLinearSolver(ctx, std::move(s)))) {
        return false;
      }
      this->linear_solver_preconditioner = std::move(p);
      return true;
    }
    return this->updateLinearSolver(ctx, std::move(s));
  }  // end of updateLinearSolver

  bool NonLinearEvolutionProblemImplementationBase::updateLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    CatchTimeSection(ctx, "NLEPIB::updateLinearSolver");
    return this->updateLinearSolver(ctx, std::move(s.linear_solver),
                                    std::move(s.preconditioner));
  }  // end of updateLinearSolver

  bool
  NonLinearEvolutionProblemImplementationBase::updateEliminationLinearSolver(
      Context& ctx, std::unique_ptr<LinearSolver> s) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::"
          "updateEliminationLinearSolver: call to this method is meaningless "
          "if PETSc is used");
    }
    if (s.get() == nullptr) {
      return ctx.registerErrorMessage("invalid linear solver");
    }
    this->elimination_linear_solver_preconditioner.reset();
    this->elimination_linear_solver = std::move(s);
    // the initial guess is not initialized, see also `setLinearSolver`
    this->elimination_linear_solver->iterative_mode = false;
    return true;
  }  // end of updateEliminationLinearSolver

  bool
  NonLinearEvolutionProblemImplementationBase::updateEliminationLinearSolver(
      Context& ctx,
      std::unique_ptr<LinearSolver> s,
      std::unique_ptr<LinearSolverPreconditioner> p) noexcept {
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "NonLinearEvolutionProblemImplementationBase::"
          "updateEliminationLinearSolver: call to this method is meaningless "
          "if PETSc is used");
    }
    if (p.get() != nullptr) {
      auto* const isolver = dynamic_cast<IterativeSolver*>(s.get());
      if (isolver != nullptr) {
        isolver->SetPreconditioner(*p);
      }
      if (isInvalid(this->updateEliminationLinearSolver(ctx, std::move(s)))) {
        return false;
      }
      this->elimination_linear_solver_preconditioner = std::move(p);
      return true;
    }
    return this->updateEliminationLinearSolver(ctx, std::move(s));
  }  // end of updateEliminationLinearSolver

  bool
  NonLinearEvolutionProblemImplementationBase::updateEliminationLinearSolver(
      Context& ctx, LinearSolverHandler s) noexcept {
    CatchTimeSection(ctx, "NLEPIB::updateEliminationLinearSolver");
    return this->updateEliminationLinearSolver(ctx, std::move(s.linear_solver),
                                               std::move(s.preconditioner));
  }  // end of updateEliminationLinearSolver

  std::optional<LinearizedOperators>
  NonLinearEvolutionProblemImplementationBase::getLinearizedOperators(
      Context& ctx, const mfem::Vector& U) noexcept {
    if (this->mgis_integrator == nullptr) {
      return ctx.registerErrorMessage(
          "no multiple material integrator defined");
    }
    return this->mgis_integrator->getLinearizedOperators(U);
  }  // end of getLinearizedOperators

  [[nodiscard]] bool NonLinearEvolutionProblemImplementationBase::
      areStiffnessOperatorsFromLastIterationAvailable() const noexcept {
    return this->hasStiffnessOperatorsBeenComputed;
  }  // end of areStiffnessOperatorsFromLastIterationAvailable

  void NonLinearEvolutionProblemImplementationBase::setPredictionPolicy(
      const PredictionPolicy& p) noexcept {
    this->prediction_policy = p;
  }  // end of setPredictionPolicy

  PredictionPolicy
  NonLinearEvolutionProblemImplementationBase::getPredictionPolicy()
      const noexcept {
    return this->prediction_policy;
  }  // end of getPredictionPolicy

  bool NonLinearEvolutionProblemImplementationBase::
      addAdditionalConvergenceCriterion(
          Context& ctx,
          std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion>
              criterion) noexcept {
#ifdef MFEM_USE_PETSC
    if (usePETSc()) {
      return ctx.registerErrorMessage(
          "additional convergence criteria are not supported when PETSc is "
          "used");
    }
#endif /* MFEM_USE_PETSC */
    this->getSolver().addAdditionalConvergenceCriterion(std::move(criterion));
    return true;
  }  // end of addAdditionalConvergenceCriterion

  AbstractNonLinearSolver&
  NonLinearEvolutionProblemImplementationBase::getSolver() noexcept {
    return *this->solver;
  }  // end of getSolver

  NonLinearResolutionOutput NonLinearEvolutionProblemImplementationBase::solve(
      Context& ctx, const real t, const real dt) noexcept {
    CatchTimeSection(ctx, "NLEPIB::solve");
    NonLinearResolutionOutput output;

    // the linear solver is required by the prediction step and by the non
    // linear solver: it is checked at the beginning of the solve step. The
    // resulting failure is not a convergence failure: the solve step is
    // abandoned and reported as such
    if (!usePETSc() && this->linear_solver.get() == nullptr) {
      std::ignore = ctx.registerErrorMessage(
          "solve: the linear solver is not set (use setLinearSolver)");
      output.status = false;
      output.convergenceFailure = false;
      return output;
    }

    if (this->prediction_policy.strategy !=
        PredictionStrategy::DEFAULT_PREDICTION) {
      const auto onorm = this->computePrediction(ctx, t, dt);
      if (isInvalid(onorm)) {
        output.status = false;
        return output;
      }
      if (!usePETSc()) {
        if (!this->solver->setGlobalResidualReferenceNorm(ctx, *onorm)) {
          output.status = false;
          return output;
        }
      }
    }
    // see `setup`: the additional convergence criteria are skipped when
    // PETSc is used
    if (!usePETSc()) {
      this->getSolver().processAdditionalConvergenceCriterionAfterPrediction(
          ctx);
    }
    auto fill_output = [&output](auto& s) {
      output.status = s.GetConverged();
      output.iterations = s.GetNumIterations();
      output.final_residual_norm = s.GetFinalNorm();
    };
    if (usePETSc()) {
#ifdef MFEM_USE_PETSC
      mfem::Vector zero;
      // PETSc solver somehow "requires" zero as a first argument of Mult.
      // If it is not the case, one should take care of memory management.
      this->petsc_solver->Mult(zero, this->u1);
      fill_output(*(this->petsc_solver));
#else  /* MFEM_USE_PETSC */
      raise("Support for PETSc is deactivated");
#endif /* MFEM_USE_PETSC */
    } else {
      this->solver->setContext(ctx);
      this->solver->Mult(this->u0, this->u1);
      this->solver->unsetContext();
      fill_output(*(this->solver));
      output.initial_residual_norm = this->solver->GetInitialNorm();
      output.iterations_information = this->solver->getIterationsInformation();
      this->solver->unsetGlobalResidualReferenceNorm();
    }
    if (!output.status) {
      std::ignore = ctx.registerErrorMessage(
          "solve: the non linear solver did not converge");
    }
    return output;
  }  // end of solve

  NonLinearEvolutionProblemImplementationBase::
      ~NonLinearEvolutionProblemImplementationBase() = default;

}  // end of namespace mfem_mgis
