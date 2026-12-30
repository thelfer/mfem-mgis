/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx
 * \brief  a rigid body motion: uniform translation + rotation, in 2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION2D_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<2>
#include "TFEL/Math/tmatrix.hxx"

namespace mfem_mgis {

  //! \brief orientation type of the 2D motions
  using RigidBodyOrientation2D = ::tfel::math::tmatrix<2, 2, real>;

  /*!
   * \brief a rigid body motion in two dimensions
   *
   * Two-dimensional counterpart of RigidBodyMotion3D. In 2D the orientation is
   * a scalar rotation angle, so the motion stores the angle at `t = 0` and the
   * constant angular velocity; the rotation matrix is rebuilt from the angle
   * `initial_angle + angular_velocity * t` when needed. The origin moves with
   * the constant velocity `linear_velocity`. The velocity of the body material
   * point is
   *
   * ```
   * v(x, t) = linear_velocity + angular_velocity × (x - origin(t))
   * ```
   *
   * where `×` is the two-dimensional scalar cross product
   * `ω × (dx, dy) = (-ω dy, ω dx)`.
   */
  struct MFEM_MGIS_EXPORT RigidBodyMotion2D {
    /*!
     * \brief named arguments of the motion
     * \note the fields mirror the constructor parameters; they allow the
     * motion to be built with designated initializers
     */
    struct Arguments {
      //! \brief origin of the body frame at `t = 0`
      Point<2> origin;
      //! \brief constant linear velocity
      Point<2> linear_velocity;
      //! \brief initial rotation angle
      real initial_angle;
      //! \brief constant angular velocity
      real angular_velocity;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    RigidBodyMotion2D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] o: origin of the body frame at `t = 0`
     * \param[in] v: constant linear velocity
     * \param[in] a0: initial rotation angle
     * \param[in] w: constant angular velocity
     */
    RigidBodyMotion2D(Point<2> o, Point<2> v, const real a0, const real w);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the motion; the accepted keys are
     * `Origin`, `Velocity`, `Angle` and `AngularVelocity`; a missing key
     * defaults to the origin or to zero
     * \warning an exception is thrown if a parameter is invalid
     */
    RigidBodyMotion2D(Context& ctx, const Parameters& params);
    //! \brief position of the body origin at time `t`
    [[nodiscard]] Point<2> position(const real t) const noexcept;
    //! \brief rotation matrix of the body at time `t`
    [[nodiscard]] RigidBodyOrientation2D orientation(
        const real t) const noexcept;
    //! \brief maps a point of the body frame to the global frame at time `t`
    [[nodiscard]] Point<2> toGlobal(const Point<2>& local,
                                    const real t) const noexcept;
    //! \brief maps a point of the global frame to the body frame at time `t`
    [[nodiscard]] Point<2> toLocal(const Point<2>& global,
                                   const real t) const noexcept;
    //! \brief velocity of the body material point located at `global` at time
    //! `t`
    [[nodiscard]] Point<2> velocity(const Point<2>& global,
                                    const real t) const noexcept;
    //! \brief origin of the body frame at `t = 0`
    Point<2> initial_origin;
    //! \brief constant linear velocity
    Point<2> linear_velocity;
    //! \brief initial rotation angle
    real initial_angle;
    //! \brief constant angular velocity
    real angular_velocity;
  };  // end of struct RigidBodyMotion2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION2D_HXX */
