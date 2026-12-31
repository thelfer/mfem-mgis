/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBody3DBase.hxx
 * \brief  concrete base class of the three-dimensional rigid bodies on which a
 * unilateral contact can be prescribed
 * \author Thomas Helfer
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY3DBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY3DBASE_HXX

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief concrete base class of the three-dimensional rigid bodies
   *
   * It provides the default implementation of
   * AbstractRigidBody3D::distanceHessian: the curvature is reported as not
   * available, so the linearization of the contact constraint is quasi-Newton.
   * The bodies whose outer surface has a known curvature override it, see
   * \see AbstractRigidBody3D::distanceHessian.
   */
  struct MFEM_MGIS_EXPORT RigidBody3DBase : public AbstractRigidBody3D {
    //! \brief default implementation of distanceHessian: the curvature is not
    //! available, see the note of AbstractRigidBody3D::distanceHessian
    [[nodiscard]] std::optional<tfel::math::tmatrix<3, 3, real>>
    distanceHessian(const Point<3>& x, real t) const noexcept override;
  };  // end of struct RigidBody3DBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY3DBASE_HXX */