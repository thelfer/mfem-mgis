/*!
 * \file   include/MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.ixx
 * \brief  This file implements the methods of the
 * `StandardBoundaryConditionGenerator` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_IXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_IXX

namespace mfem_mgis {

  template <typename BoundaryConditionType>
  requires(
      std::derived_from<BoundaryConditionType, AbstractBoundaryCondition> ||
      std::derived_from<
          BoundaryConditionType,
          AbstractDirichletBoundaryCondition>) bool StandardBoundaryConditionGenerator<BoundaryConditionType>::
  operator()(Context& ctx,
             AbstractNonLinearEvolutionProblem& p,
             const Parameters& parameters) noexcept {
    auto bc = make_unique<BoundaryConditionType>(ctx, p, parameters);
    if (isInvalid(bc)) {
      return false;
    }
    // the addBoundaryCondition overload matching the type of the generated
    // boundary condition is selected from the static type of the pointer
    return p.addBoundaryCondition(ctx, std::move(bc));
  }  // end of operator()

  template <typename BoundaryConditionType>
  requires(
      std::derived_from<BoundaryConditionType, AbstractBoundaryCondition> ||
      std::derived_from<BoundaryConditionType,
                        AbstractDirichletBoundaryCondition>)
      StandardBoundaryConditionGenerator<BoundaryConditionType>::
          ~StandardBoundaryConditionGenerator() noexcept = default;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_IXX */