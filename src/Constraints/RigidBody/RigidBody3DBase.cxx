/*!
 * \file   src/Constraints/RigidBody/RigidBody3DBase.cxx
 * \brief  implementation of RigidBody3DBase
 * \author Thomas Helfer
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Constraints/RigidBody/RigidBody3DBase.hxx"

namespace mfem_mgis {

  std::optional<tfel::math::tmatrix<3, 3, real>>
  RigidBody3DBase::distanceHessian(const Point<3>& x, real t)
      const noexcept {
    (void)x;
    (void)t;
    // the default implementation reports that the curvature is not available:
    // the linearization of the contact constraint is then quasi-Newton, the
    // contact normal still following the deformed position of the nodes, see
    // the warning of RigidBodyUnilateralContact
    return std::nullopt;
  }  // end of RigidBody3DBase::distanceHessian

}  // end of namespace mfem_mgis