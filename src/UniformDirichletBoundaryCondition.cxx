/*!
 * \file   UniformDirichletBoundaryCondition.cxx
 * \brief  This file implements the `UniformDirichletBoundaryCondition` class
 * \author Thomas Helfer
 * \date   18/03/2021
 */

#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"

namespace mfem_mgis {

  //! \brief build a loading evolution whose value is always zero
  [[nodiscard]] static std::shared_ptr<AbstractLoadingEvolution>
  zeroLoadingEvolution() {
    return std::make_shared<FunctionLoadingEvolution>(
        [](const real) noexcept { return real(0); });
  }  // end of zeroLoadingEvolution

  //! \brief build the loading evolution handle defined by the
  //! `LoadingEvolution` parameter, which is either a string naming a loading
  //! evolution registered in the problem or a function returning the imposed
  //! values. The default value is zero
  [[nodiscard]] static LoadingEvolutionHandle dirichletLoadingEvolution(
      const AbstractNonLinearEvolutionProblem& p, const Parameters& params) {
    if (!contains(params, "LoadingEvolution")) {
      return LoadingEvolutionHandle(zeroLoadingEvolution());
    }
    return LoadingEvolutionHandle(p, params, "LoadingEvolution");
  }  // end of dirichletLoadingEvolution

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      AbstractNonLinearEvolutionProblem& p, const Parameters& params)
      : DirichletBoundaryConditionBase(
            p.getFiniteElementDiscretization(),
            getBoundariesIdentifiers(throwing, p, params, false),
            get<size_type>(throwing, params, "Component")),
        loading_evolution(dirichletLoadingEvolution(p, params)) {
    checkParameters(throwing, params,
                    std::vector<std::string>{"Boundary", "Boundaries",
                                             "Component", "LoadingEvolution"});
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const size_type bid,
      const size_type c)
      : DirichletBoundaryConditionBase(fed, {bid}, c),
        loading_evolution(zeroLoadingEvolution()) {
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const size_type bid,
      const size_type c,
      std::function<real(const real)> uvalues)
      : DirichletBoundaryConditionBase(fed, {bid}, c),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(uvalues))) {
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const size_type bid,
      const size_type c,
      std::shared_ptr<AbstractLoadingEvolution> loading)
      : DirichletBoundaryConditionBase(fed, {bid}, c),
        loading_evolution(std::move(loading)) {
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const std::string_view bid,
      const size_type c)
      : DirichletBoundaryConditionBase(
            fed, getBoundariesIdentifiers(throwing, fed, bid), c),
        loading_evolution(zeroLoadingEvolution()) {
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const std::string_view bid,
      const size_type c,
      std::function<real(const real)> uvalues)
      : DirichletBoundaryConditionBase(
            fed, getBoundariesIdentifiers(throwing, fed, bid), c),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(uvalues))) {
  }  // end of UniformDirichletBoundaryCondition

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      const FiniteElementDiscretization& fed,
      const std::string_view bid,
      const size_type c,
      std::shared_ptr<AbstractLoadingEvolution> loading)
      : DirichletBoundaryConditionBase(
            fed, getBoundariesIdentifiers(throwing, fed, bid), c),
        loading_evolution(std::move(loading)) {
  }  // end of UniformDirichletBoundaryCondition

  const LoadingEvolutionManager*
  UniformDirichletBoundaryCondition::getLoadingEvolutionManager()
      const noexcept {
    return this->loading_evolution.getLoadingEvolutionManager();
  }  // end of getLoadingEvolutionManager

  void UniformDirichletBoundaryCondition::updateImposedValues(
      mfem::Vector& u, const real t) const {
    // The loading evolution may not be able to provide a value. The errors
    // are reported through the context by the handle and by the loading
    // evolution itself and are converted into exceptions, as the previous
    // implementations letting the exceptions thrown by the user-provided
    // function propagate
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto evolution = this->loading_evolution.get(ctx) | or_raise;
    const auto uv = evolution->getValue(ctx, t) | or_raise;
    for (const auto& dof : this->dofs) {
      u[dof] = uv;
    }
  }  // end of updateImposedValues

  void UniformDirichletBoundaryCondition::setImposedValuesIncrements(
      mfem::Vector& du, const real ti, const real te, const real f) const {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto evolution = this->loading_evolution.get(ctx) | or_raise;
    const auto uv_ti = evolution->getValue(ctx, ti) | or_raise;
    const auto uv_te = evolution->getValue(ctx, te) | or_raise;
    const auto duv = f * (uv_te - uv_ti);
    for (const auto& dof : this->dofs) {
      du[dof] = duv;
    }
  }  // end of setImposedValuesIncrements

  UniformDirichletBoundaryCondition::~UniformDirichletBoundaryCondition() =
      default;

}  // end of namespace mfem_mgis