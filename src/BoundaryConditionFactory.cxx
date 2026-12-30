/*!
 * \file   src/BoundaryConditionFactory.cxx
 * \brief  This file implements the `BoundaryConditionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <string_view>
#include <utility>
#include "MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformHeatSourceBoundaryCondition.hxx"

namespace mfem_mgis {

  AbstractBoundaryConditionGenerator::
      ~AbstractBoundaryConditionGenerator() noexcept = default;

  BoundaryConditionFactory& BoundaryConditionFactory::get() noexcept {
    static BoundaryConditionFactory f;
    return f;
  }

  BoundaryConditionFactory::BoundaryConditionFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto gd = make_unique<StandardBoundaryConditionGenerator<
                  UniformDirichletBoundaryCondition>>(ctx) |
              or_die;
    this->add(ctx, "UniformDirichlet", std::move(gd)) | or_die;
    auto gp = make_unique<StandardBoundaryConditionGenerator<
                  UniformImposedPressureBoundaryCondition>>(ctx) |
              or_die;
    this->add(ctx, "UniformImposedPressure", std::move(gp)) | or_die;
    auto gh = make_unique<StandardBoundaryConditionGenerator<
                  UniformHeatSourceBoundaryCondition>>(ctx) |
              or_die;
    this->add(ctx, "UniformHeatSource", std::move(gh)) | or_die;
  }  // end of BoundaryConditionFactory::BoundaryConditionFactory

  bool BoundaryConditionFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractBoundaryConditionGenerator> g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage("a boundary condition named '" +
                                      std::string{n} +
                                      "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

  bool BoundaryConditionFactory::contains(std::string_view n) const noexcept {
    return this->generators.contains(std::string{n});
  }  // end of contains

  bool BoundaryConditionFactory::generate(
      Context& ctx,
      std::string_view n,
      AbstractNonLinearEvolutionProblem& p,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage("no boundary condition named '" +
                                      std::string{n} + "' declared");
    }
    // the generator adds the boundary condition to the problem; the error
    // messages are registered by the generator itself
    return pg->second->operator()(ctx, p, parameters);
  }  // end of generate

  BoundaryConditionFactory::~BoundaryConditionFactory() = default;

}  // end of namespace mfem_mgis