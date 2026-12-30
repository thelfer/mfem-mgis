/*!
 * \file   NonLinearSolverFactory.cxx
 * \brief  This file implements the `NonLinearSolverFactory` class
 * \author Thomas Helfer
 * \date   20/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/UnconstrainedNewtonSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverFactory.hxx"

namespace mfem_mgis {

  AbstractNonLinearSolverGenerator::
      ~AbstractNonLinearSolverGenerator() noexcept = default;

  NonLinearSolverFactory& NonLinearSolverFactory::get() noexcept {
    static NonLinearSolverFactory f;
    return f;
  }

  NonLinearSolverFactory::NonLinearSolverFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto g = make_unique<StandardNonLinearSolverGenerator<NewtonSolver>>(ctx) |
             or_die;
    this->add(ctx, "Newton", std::move(g)) | or_die;
    auto gu = make_unique<StandardNonLinearSolverGenerator<
        UnconstrainedNewtonSolver>>(ctx) |
              or_die;
    this->add(ctx, "UnconstrainedNewton", std::move(gu)) | or_die;
    auto gc = make_unique<StandardNonLinearSolverGenerator<
        ConstrainedNewtonSolver>>(ctx) | or_die;
    this->add(ctx, "ConstrainedNewton", std::move(gc)) | or_die;
  }  // end of NonLinearSolverFactory

  bool NonLinearSolverFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractNonLinearSolverGenerator> g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage("a nonlinear solver named '" +
                                      std::string{n} +
                                      "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

#ifdef MFEM_USE_MPI

  std::unique_ptr<AbstractNonLinearSolver> NonLinearSolverFactory::generate(
      Context& ctx,
      std::string_view n,
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage("no nonlinear solver named '" +
                                      std::string{n} + "' declared");
    }
    auto ptr = pg->second->operator()(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage("generation of nonlinear solver '" +
                                      std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

#endif /* MFEM_USE_MPI */

  std::unique_ptr<AbstractNonLinearSolver> NonLinearSolverFactory::generate(
      Context& ctx,
      std::string_view n,
      NonLinearEvolutionProblemImplementation<false>& p,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage("no nonlinear solver named '" +
                                      std::string{n} + "' declared");
    }
    auto ptr = pg->second->operator()(ctx, p, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage("generation of nonlinear solver '" +
                                      std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

  NonLinearSolverFactory::~NonLinearSolverFactory() = default;

}  // end of namespace mfem_mgis
