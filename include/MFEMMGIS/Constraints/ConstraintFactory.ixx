/*!
 * \file   include/MFEMMGIS/Constraints/ConstraintFactory.ixx
 * \brief  This file implements the methods of the
 * `StandardConstraintGenerator` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_IXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_IXX

namespace mfem_mgis {

  template <std::derived_from<AbstractConstraint> ConstraintType>
  std::unique_ptr<AbstractConstraint>
  StandardConstraintGenerator<ConstraintType>::operator()(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const Parameters& parameters) noexcept {
    return make_unique<ConstraintType>(ctx, fed, parameters);
  }  // end of operator()

  template <std::derived_from<AbstractConstraint> ConstraintType>
  StandardConstraintGenerator<
      ConstraintType>::~StandardConstraintGenerator() noexcept = default;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_IXX */