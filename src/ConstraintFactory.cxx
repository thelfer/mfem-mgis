/*!
 * \file   src/ConstraintFactory.cxx
 * \brief  This file implements the `ConstraintFactory` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"
#ifdef MGIS_HAVE_TFEL
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#endif /* MGIS_HAVE_TFEL */

namespace mfem_mgis {

  AbstractConstraintGenerator::~AbstractConstraintGenerator() noexcept =
      default;

  ConstraintFactory& ConstraintFactory::get() noexcept {
    static ConstraintFactory f;
    return f;
  }

  ConstraintFactory::ConstraintFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto g =
        make_unique<
            StandardConstraintGenerator<ImposedNormalDisplacementConstraint>>(
            ctx) |
        or_die;
    this->add(ctx, "ImposedNormalDisplacement", std::move(g)) | or_die;
    auto gu =
        make_unique<
            StandardConstraintGenerator<UniformNormalDisplacementConstraint>>(
            ctx) |
        or_die;
    this->add(ctx, "UniformNormalDisplacement", std::move(gu)) | or_die;
    auto gf =
        make_unique<StandardConstraintGenerator<FractureSurfaceConstraint>>(
            ctx) |
        or_die;
    this->add(ctx, "FractureSurface", std::move(gf)) | or_die;
#ifdef MGIS_HAVE_TFEL
    auto gr =
        make_unique<StandardConstraintGenerator<RigidBodyUnilateralContact>>(
            ctx) |
        or_die;
    this->add(ctx, "RigidBodyUnilateralContact", std::move(gr)) | or_die;
#endif /* MGIS_HAVE_TFEL */
  }    // end of ConstraintFactory::ConstraintFactory

  bool ConstraintFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractConstraintGenerator> g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage("a multi-point constraint named '" +
                                      std::string{n} +
                                      "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

  bool ConstraintFactory::contains(std::string_view n) const noexcept {
    return this->generators.contains(std::string{n});
  }  // end of contains

  std::unique_ptr<AbstractConstraint> ConstraintFactory::generate(
      Context& ctx,
      std::string_view n,
      const FiniteElementDiscretization& fed,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage("no multi-point constraint named '" +
                                      std::string{n} + "' declared");
    }
    auto ptr = pg->second->operator()(ctx, fed, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage("generation of multi-point constraint '" +
                                      std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

  ConstraintFactory::~ConstraintFactory() = default;

}  // end of namespace mfem_mgis
