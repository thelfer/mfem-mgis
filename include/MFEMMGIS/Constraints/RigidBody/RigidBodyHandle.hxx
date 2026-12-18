/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx
 * \brief  a type-erased handle over a two- or three-dimensional rigid body
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYHANDLE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYHANDLE_HXX

#include <memory>
#include <variant>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a thin type-erased handle over a rigid body
   *
   * The two-dimensional and three-dimensional rigid bodies are disjoint
   * families (they have no common base and operate on points of different
   * sizes). This handle lets a client — typically
   * RigidBodyUnilateralContact — hold either of them behind a single
   * interface, so the contact logic is written once. The active family is
   * chosen once, from the mesh dimension; the distance/normal/velocity
   * operations are then selected by overload resolution on the point size,
   * which avoids any template.
   *
   * \note the handle is movable but not copyable: it owns the body it wraps.
   */
  struct MFEM_MGIS_EXPORT RigidBodyHandle {
    /*!
     * \brief constructor wrapping a two-dimensional rigid body
     * \param[in] b: the body to wrap
     */
    RigidBodyHandle(std::unique_ptr<AbstractRigidBody2D> b);
    /*!
     * \brief constructor wrapping a three-dimensional rigid body
     * \param[in] b: the body to wrap
     */
    RigidBodyHandle(std::unique_ptr<AbstractRigidBody3D> b);
    //! \brief reports whether the wrapped body carries a rigid-body motion
    bool hasMotion() const noexcept;
    //! \brief signed distance from `x` to the outer surface at time `t`
    real distance(const Point<2>& x, real t) const noexcept;
    //! \brief signed distance from `x` to the outer surface at time `t`
    real distance(const Point<3>& x, real t) const noexcept;
    //! \brief outward unit normal at time `t`
    Point<2> normal(const Point<2>& x, real t) const noexcept;
    //! \brief outward unit normal at time `t`
    Point<3> normal(const Point<3>& x, real t) const noexcept;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<2> velocity(const Point<2>& x, real t) const noexcept;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<3> velocity(const Point<3>& x, real t) const noexcept;

   private:
    //! the wrapped body, of the family selected at construction
    std::variant<std::unique_ptr<AbstractRigidBody2D>,
                 std::unique_ptr<AbstractRigidBody3D>>
        body;
  };  // end of struct RigidBodyHandle

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYHANDLE_HXX */