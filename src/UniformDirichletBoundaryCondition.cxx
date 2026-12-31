/*!
 * \file   UniformDirichletBoundaryCondition.cxx
 * \brief  This file implements the `UniformDirichletBoundaryCondition` class
 * \author Thomas Helfer
 * \date   18/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  //! \brief validate the parameters and return them: this allows the
  //! constructors to validate the parameters before those are consumed by the
  //! member initializers
  template <typename AllowedKeys>
  static const Parameters& validatedParameters(
      attributes::Throwing may_throw, const Parameters& params,
      const AllowedKeys& allowed) {
    auto validator = ParametersValidator{};
    if constexpr (requires { allowed.begin()->second; }) {
      for (const auto& [k, d] : allowed) {
        validator.add(k, d);
      }
    } else {
      for (const auto& k : allowed) {
        validator.add(k);
      }
    }
    validator.validate(may_throw, params);
    return params;
  }  // end of validatedParameters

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
      Context& ctx,
      const AbstractNonLinearEvolutionProblem& p,
      const Parameters& params) {
    if (!contains(params, "LoadingEvolution")) {
      return LoadingEvolutionHandle(zeroLoadingEvolution());
    }
    return LoadingEvolutionHandle(ctx, p, params, "LoadingEvolution");
  }  // end of dirichletLoadingEvolution

  UniformDirichletBoundaryCondition::UniformDirichletBoundaryCondition(
      Context& ctx,
      AbstractNonLinearEvolutionProblem& p,
      const Parameters& params)
      : DirichletBoundaryConditionBase(
            p.getFiniteElementDiscretization(),
            getBoundariesIdentifiers(
                throwing, p,
                validatedParameters(
                    throwing, params,
                    std::vector<std::string>{"Boundary", "Boundaries",
                                             "Component", "LoadingEvolution"}),
                false),
            get<size_type>(
                throwing,
                validatedParameters(
                    throwing, params,
                    std::vector<std::string>{"Boundary", "Boundaries",
                                             "Component", "LoadingEvolution"}),
                "Component")),
        loading_evolution(dirichletLoadingEvolution(
            ctx,
            p,
            validatedParameters(
                throwing, params,
                std::vector<std::string>{"Boundary", "Boundaries",
                                         "Component", "LoadingEvolution"}))) {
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

  OptionalReference<const LoadingEvolutionManager>
  UniformDirichletBoundaryCondition::getLoadingEvolutionManager()
      const noexcept {
    return this->loading_evolution.getLoadingEvolutionManager();
  }  // end of getLoadingEvolutionManager

  [[nodiscard]] bool UniformDirichletBoundaryCondition::updateImposedValues(
      Context& ctx, mfem::Vector& u, const real t) const noexcept {
    // The loading evolution may not be able to provide a value: the errors
    // are reported through the context by the handle and by the loading
    // evolution itself
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto uv = (*evolution)->getValue(ctx, t);
    if (isInvalid(uv)) {
      return false;
    }
    for (const auto& dof : this->dofs) {
      u[dof] = *uv;
    }
    return true;
  }  // end of updateImposedValues

  [[nodiscard]] bool
  UniformDirichletBoundaryCondition::setImposedValuesIncrements(
      Context& ctx,
      mfem::Vector& du,
      const real ti,
      const real te,
      const real f) const noexcept {
    // The loading evolution may not be able to provide values: the errors
    // are reported through the context by the handle and by the loading
    // evolution itself
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto uv_ti = (*evolution)->getValue(ctx, ti);
    if (isInvalid(uv_ti)) {
      return false;
    }
    const auto uv_te = (*evolution)->getValue(ctx, te);
    if (isInvalid(uv_te)) {
      return false;
    }
    const auto duv = f * (*uv_te - *uv_ti);
    for (const auto& dof : this->dofs) {
      du[dof] = duv;
    }
    return true;
  }  // end of setImposedValuesIncrements

  UniformDirichletBoundaryCondition::~UniformDirichletBoundaryCondition() =
      default;

}  // end of namespace mfem_mgis