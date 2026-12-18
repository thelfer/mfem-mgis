/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx
 * \brief  Base class of the two-dimensional rigid bodies on which a
 * unilateral contact can be prescribed
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<2>

namespace mfem_mgis {

  /*!
   * \brief base class of the two-dimensional rigid bodies
   *
   * Two-dimensional counterpart of AbstractRigidBody3D: it provides, for a
   * point `x` of the global frame and a time `t`, the signed distance to the
   * outer surface, the outward unit normal and the velocity of the body
   * material point at the contact. The distance and the normal are evaluated
   * at the point of the outer surface closest to `x`.
   *
   * \note this is the two-dimensional family; the three-dimensional family is
   * described by AbstractRigidBody3D. The two families are disjoint: there is
   * no common (templated) base.
   */
  struct MFEM_MGIS_EXPORT AbstractRigidBody2D {
    virtual ~AbstractRigidBody2D() noexcept = default;
    //! \brief signed distance from the point `x` to the outer surface at time
    //! `t`; positive as long as `x` does not penetrate the body
    virtual real distance(const Point<2>& x, real t) const noexcept = 0;
    //! \brief outward unit normal of the outer surface at the point closest to
    //! `x`, at time `t`
    virtual Point<2> normal(const Point<2>& x, real t) const noexcept = 0;
    //! \brief velocity of the body material point at the contact, at time `t`
    virtual Point<2> velocity(const Point<2>& x, real t) const noexcept = 0;
    //! \brief declares whether the body carries a prescribed rigid-body
    //! motion; the friction models rely on it to skip the rigid-body velocity
    //! when there is none
    virtual bool hasMotion() const noexcept = 0;
  };  // end of struct AbstractRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX */