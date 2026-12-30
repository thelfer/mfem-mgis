/*!
 * \file   src/Constraints/RigidBody/AbstractRigidBody2D.cxx
 * \brief  implementation of AbstractRigidBody2D
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"

namespace mfem_mgis {

  std::optional<tfel::math::tmatrix<2, 2, real>>
  AbstractRigidBody2D::distanceHessian(const Point<2>& x, real t)
      const noexcept {
    (void)x;
    (void)t;
    // the default implementation reports that the curvature is not available:
    // the linearization of the contact constraint is then quasi-Newton, the
    // contact normal still following the deformed position of the nodes, see
    // the warning of RigidBodyUnilateralContact
    return std::nullopt;
  }  // end of distanceHessian

}  // end of namespace mfem_mgis