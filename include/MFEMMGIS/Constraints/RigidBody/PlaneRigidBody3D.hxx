/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx
 * \brief  a planar rigid body in three dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_PLANERIGIDBODY3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_PLANERIGIDBODY3D_HXX

#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is a plane
   *
   * The plane is given, in the body frame, by a point `point` lying on it and
   * a unit normal `normal`; the motion places it in the global frame. The
   * signed distance of a global point `x` is therefore evaluated in the body
   * frame and the normal is rotated back to the global frame:
   *
   * ```
   * d(x, t)  = (toLocal(x, t) - point) . normal
   * n(x, t)  = orientation(t) . normal
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the plane is fixed: its body frame coincides
   * with the global frame, the normal is constant and its velocity vanishes.
   *
   * For a plane the closest point and the normal do not depend on `x`, so this
   * is the exact finite-strain treatment (no linearisation).
   */
  struct MFEM_MGIS_EXPORT PlaneRigidBody3D : public AbstractRigidBody3D {
    /*!
     * \brief named arguments of the plane
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief a point of the plane, in the body frame
      Point<3> origin;
      //! \brief the unit normal of the plane, in the body frame
      Point<3> normal;
      //! \brief the rigid body motion; \c std::nullopt for a fixed plane
      std::optional<RigidBodyMotion3D> motion;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    PlaneRigidBody3D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] p: a point of the plane, in the body frame
     * \param[in] n: the unit normal of the plane, in the body frame
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed plane
     */
    PlaneRigidBody3D(Point<3> p,
                     Point<3> n,
                     std::optional<RigidBodyMotion3D> m);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required keys are
     * `Origin` and `Normal`; the optional key `Motion` holds the parameters
     * of the rigid body motion
     * \warning an exception is thrown if a parameter is invalid
     */
    PlaneRigidBody3D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the plane at time `t`
    real distance(const Point<3>& x, const real t) const noexcept override;
    //! \brief unit normal of the plane at time `t`
    Point<3> normal(const Point<3>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<3> velocity(const Point<3>& x, const real t) const noexcept override;
    //! \brief reports whether the plane carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion3D& motion) noexcept override;
    //! \brief a point of the plane, in the body frame
    Point<3> point;
    //! \brief the unit normal of the plane, in the body frame
    Point<3> normal_dir;
    //! \brief the rigid body motion, if the plane is moving
    std::optional<RigidBodyMotion3D> motion;
  };  // end of struct PlaneRigidBody3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_PLANERIGIDBODY3D_HXX */
