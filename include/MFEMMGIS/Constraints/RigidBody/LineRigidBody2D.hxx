/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx
 * \brief  a linear rigid body in two dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_LINEARIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_LINEARIGIDBODY2D_HXX

#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is a line
   *
   * Two-dimensional counterpart of PlaneRigidBody3D. The line is given, in the
   * body frame, by a point `point` lying on it and a unit normal `normal`; the
   * motion places it in the global frame:
   *
   * ```
   * d(x, t)  = (toLocal(x, t) - point) . normal
   * n(x, t)  = orientation(t) . normal
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the line is fixed: its body frame coincides
   * with the global frame, the normal is constant and its velocity vanishes.
   *
   * For a line the closest point and the normal do not depend on `x`, so this
   * is the exact finite-strain treatment (no linearisation).
   */
  struct MFEM_MGIS_EXPORT LineRigidBody2D : public AbstractRigidBody2D {
    /*!
     * \brief constructor
     * \param[in] p: a point of the line, in the body frame
     * \param[in] n: the unit normal of the line, in the body frame
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed line
     */
    LineRigidBody2D(Point<2> p, Point<2> n, std::optional<RigidBodyMotion2D> m);
    //! \brief signed distance from `x` to the line at time `t`
    real distance(const Point<2>& x, const real t) const noexcept override;
    //! \brief unit normal of the line at time `t`
    Point<2> normal(const Point<2>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override;
    //! \brief reports whether the line carries a rigid-body motion
    bool hasMotion() const noexcept override;
    //! \brief a point of the line, in the body frame
    Point<2> point;
    //! \brief the unit normal of the line, in the body frame
    Point<2> normal_dir;
    //! \brief the rigid body motion, if the line is moving
    std::optional<RigidBodyMotion2D> motion;
  };  // end of struct LineRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_LINEARIGIDBODY2D_HXX */