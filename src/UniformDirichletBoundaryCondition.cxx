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

  //! \brief build the loading evolution defined by the `LoadingEvolution`
  //! parameter, which is a function returning the imposed values. The default
  //! value is zero
  [[nodiscard]] static std::shared_ptr<AbstractLoadingEvolution>
  loadingEvolutionFromParameters(const Parameters& params) {
    auto fun = get_if<std::function<real(const real)>>(
        may_throw, params, "LoadingEvolution",
        std::function<real(const real)>(
            [](const real) noexcept { return real(0); }));
    return std::make_shared<FunctionLoadingEvolution>(std::move(fun));
  }  // end of loadingEvolutionFromParameters

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      AbstractNonLinearEvolutionProblem& p, const Parameters& params)
      : DirichletBoundaryConditionBase(
            p.getFiniteElementDiscretization(),
            getBoundariesIdentifiers(throwing, p, params, false),
            get<size_type>(throwing, params, "Component")) {
    checkParameters(throwing, params,
                    std::vector<std::string>{"Boundary", "Boundaries",
                                             "Component", "LoadingEvolution"});
    this->loading_evolution = loadingEvolutionFromParameters(params);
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
    if (!this->loading_evolution) {
      raise(
          "UniformDirichletBoundaryCondition::"
          "UniformDirichletBoundaryCondition: invalid loading evolution");
    }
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
    if (!this->loading_evolution) {
      raise(
          "UniformDirichletBoundaryCondition::"
          "UniformDirichletBoundaryCondition: invalid loading evolution");
    }
  }  // end of UniformDirichletBoundaryCondition

  void UniformDirichletBoundaryCondition::updateImposedValues(
      mfem::Vector& u, const real t) const {
    // The loading evolution may not be able to provide a value. The error is
    // reported through the context by the loading evolution itself and is
    // converted into an exception, as the previous implementations letting
    // the exceptions thrown by the user-provided function propagate
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto uv = this->loading_evolution->getValue(ctx, t) | or_raise;
    for (const auto& dof : this->dofs) {
      u[dof] = uv;
    }
  }  // end of updateImposedValues

  void UniformDirichletBoundaryCondition::setImposedValuesIncrements(
      mfem::Vector& du, const real ti, const real te, const real f) const {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto uv_ti = this->loading_evolution->getValue(ctx, ti) | or_raise;
    const auto uv_te = this->loading_evolution->getValue(ctx, te) | or_raise;
    const auto duv = f * (uv_te - uv_ti);
    for (const auto& dof : this->dofs) {
      du[dof] = duv;
    }
  }  // end of setImposedValuesIncrements

  UniformDirichletBoundaryCondition::~UniformDirichletBoundaryCondition() =
      default;

}  // end of namespace mfem_mgis