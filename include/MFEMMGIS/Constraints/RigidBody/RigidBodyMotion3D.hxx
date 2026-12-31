/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx
 * \brief  a rigid body motion: uniform translation + rotation, in 3D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION3D_HXX

#include "TFEL/Math/tmatrix.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<3>

namespace mfem_mgis {

  //! \brief orientation type of the 3D motions
  using RigidBodyOrientation3D = ::tfel::math::tmatrix<3, 3, real>;

  /*!
   * \brief a rigid body motion in three dimensions
   *
   * The motion is a uniform translation plus a rotation: the origin moves with
   * the constant velocity `linear_velocity` and the orientation evolves from
   * `initial_orientation` under the constant angular velocity
   * `angular_velocity`. It provides the pose (the local-to-global and
   * global-to-local maps) and the velocity of the body material point, which
   * is what the future friction models need:
   *
   * ```
   * v(x, t) = linear_velocity + angular_velocity × (x - origin(t))
   * ```
   *
   * \note the orientation at time `t` is obtained by integrating the constant
   * angular velocity (Rodrigues formula); see the implementation.
   */
  struct MFEM_MGIS_EXPORT RigidBodyMotion3D {
    /*!
     * \brief named arguments of the motion
     * \note the fields mirror the constructor parameters; they allow the
     * motion to be built with designated initializers
     */
    struct Arguments {
      //! \brief origin of the body frame at `t = 0`
      Point<3> origin;
      //! \brief constant linear velocity
      Point<3> linear_velocity;
      //! \brief initial orientation
      RigidBodyOrientation3D initial_orientation;
      //! \brief constant angular velocity
      Point<3> angular_velocity;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    RigidBodyMotion3D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] o: origin of the body frame at `t = 0`
     * \param[in] v: constant linear velocity
     * \param[in] r0: initial orientation
     * \param[in] w: constant angular velocity
     */
    RigidBodyMotion3D(Point<3> o,
                      Point<3> v,
                      RigidBodyOrientation3D r0,
                      Point<3> w);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the motion; the accepted keys are
     * `Origin`, `Velocity` and `AngularVelocity`; a missing key defaults to
     * the origin, to zero or to the identity orientation
     * \warning an exception is thrown if a parameter is invalid
     */
    RigidBodyMotion3D(Context& ctx, const Parameters& params);
    //! \brief position of the body origin at time `t`
    [[nodiscard]] Point<3> position(const real t) const noexcept;
    //! \brief orientation of the body at time `t`
    [[nodiscard]] RigidBodyOrientation3D orientation(
        const real t) const noexcept;
    //! \brief maps a point of the body frame to the global frame at time `t`
    [[nodiscard]] Point<3> toGlobal(const Point<3>& local,
                                    const real t) const noexcept;
    //! \brief maps a point of the global frame to the body frame at time `t`
    [[nodiscard]] Point<3> toLocal(const Point<3>& global,
                                   const real t) const noexcept;
    //! \brief velocity of the body material point located at `global` at time
    //! `t`
    [[nodiscard]] Point<3> velocity(const Point<3>& global,
                                    const real t) const noexcept;
    //! \brief origin of the body frame at `t = 0`
    Point<3> initial_origin;
    //! \brief constant linear velocity
    Point<3> linear_velocity;
    //! \brief initial orientation
    RigidBodyOrientation3D initial_orientation;
    //! \brief constant angular velocity
    Point<3> angular_velocity;
  };  // end of struct RigidBodyMotion3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYMOTION3D_HXX */
