/*!
 * \file   src/NonLinearSolverConvergenceCriterionFactory.cxx
 * \brief  This file implements the
 * `NonLinearSolverConvergenceCriterionFactory` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"
#include "MFEMMGIS/NonLinearSolvers/L2ConvergenceCriterion.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.hxx"

namespace mfem_mgis {

  AbstractNonLinearSolverConvergenceCriterionGenerator::
      ~AbstractNonLinearSolverConvergenceCriterionGenerator() noexcept =
          default;

  NonLinearSolverConvergenceCriterionFactory&
  NonLinearSolverConvergenceCriterionFactory::get() noexcept {
    static NonLinearSolverConvergenceCriterionFactory f;
    return f;
  }

  NonLinearSolverConvergenceCriterionFactory::
      NonLinearSolverConvergenceCriterionFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto g = make_unique<StandardNonLinearSolverConvergenceCriterionGenerator<
                 L2ConvergenceCriterion>>(ctx) |
             or_die;
    this->add(ctx, "L2", std::move(g)) | or_die;
    auto g_elt =
        make_unique<StandardNonLinearSolverConvergenceCriterionGenerator<
            ElementaryResidualConvergenceCriterion>>(ctx) |
        or_die;
    this->add(ctx, "ElementaryResidual", std::move(g_elt)) | or_die;
  }  // end of NonLinearSolverConvergenceCriterionFactory

  bool NonLinearSolverConvergenceCriterionFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractNonLinearSolverConvergenceCriterionGenerator>
          g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage(
          "a nonlinear solver convergence criterion named '" + std::string{n} +
          "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

#ifdef MFEM_USE_MPI

  std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
  NonLinearSolverConvergenceCriterionFactory::generate(
      Context& ctx,
      std::string_view n,
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage(
          "no nonlinear solver convergence criterion named '" + std::string{n} +
          "' declared");
    }
    auto ptr = pg->second->operator()(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage(
          "generation of nonlinear solver convergence criterion '" +
          std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

#endif /* MFEM_USE_MPI */

  std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
  NonLinearSolverConvergenceCriterionFactory::generate(
      Context& ctx,
      std::string_view n,
      NonLinearEvolutionProblemImplementation<false>& p,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage(
          "no nonlinear solver convergence criterion named '" + std::string{n} +
          "' declared");
    }
    auto ptr = pg->second->operator()(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage(
          "generation of nonlinear solver convergence criterion '" +
          std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

  NonLinearSolverConvergenceCriterionFactory::
      ~NonLinearSolverConvergenceCriterionFactory() = default;

}  // end of namespace mfem_mgis
