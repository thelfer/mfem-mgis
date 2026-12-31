/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBody2DBase.hxx
 * \brief  concrete base class of the two-dimensional rigid bodies on which a
 * unilateral contact can be prescribed
 * \author Thomas Helfer
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY2DBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY2DBASE_HXX

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief concrete base class of the two-dimensional rigid bodies
   *
   * It provides the default implementation of
   * AbstractRigidBody2D::distanceHessian: the curvature is reported as not
   * available, so the linearization of the contact constraint is quasi-Newton.
   * The bodies whose outer surface has a known curvature override it, see
   * \see AbstractRigidBody2D::distanceHessian.
   */
  struct MFEM_MGIS_EXPORT RigidBody2DBase : public AbstractRigidBody2D {
    //! \brief default implementation of distanceHessian: the curvature is not
    //! available, see the note of AbstractRigidBody2D::distanceHessian
    [[nodiscard]] std::optional<tfel::math::tmatrix<2, 2, real>>
    distanceHessian(const Point<2>& x, real t) const noexcept override;
  };  // end of struct RigidBody2DBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODY2DBASE_HXX */