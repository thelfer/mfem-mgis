/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx
 * \brief  an ellipsoidal rigid body in three dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSOIDRIGIDBODY3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSOIDRIGIDBODY3D_HXX

#include <array>
#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is an ellipsoid
   *
   * The ellipsoid is given, in the body frame, by its `center`, the three
   * semi-axis lengths `semi_axes` and the orientation `axes` whose columns are
   * the semi-axis directions; the motion places it in the global frame. The
   * signed distance and the outward normal are derived from the closest point
   * of the ellipsoid to the query point, which requires an iterative solve
   * (the ellipsoid is curved and has no closed-form distance):
   *
   * ```
   * d(x, t)  = signed distance from toLocal(x, t) to the ellipsoid
   * n(x, t)  = orientation(t) . axes . normal_at_closest_point
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the ellipsoid is fixed, but it keeps the
   * orientation `axes`.
   *
   * \note unlike the plane and the sphere, here the normal is evaluated at the
   * point of the ellipsoid closest to `x`, not at `x` itself.
   */
  struct MFEM_MGIS_EXPORT EllipsoidRigidBody3D : public AbstractRigidBody3D {
    /*!
     * \brief named arguments of the ellipsoid
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief the center of the ellipsoid, in the body frame
      Point<3> center;
      //! \brief the three semi-axis lengths, in the body frame
      std::array<real, 3> semi_axes;
      //! \brief the orientation of the semi-axes, in the body frame
      RigidBodyOrientation3D axes;
      //! \brief the rigid body motion; \c std::nullopt for a fixed ellipsoid
      std::optional<RigidBodyMotion3D> motion;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    EllipsoidRigidBody3D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] c: the center of the ellipsoid, in the body frame
     * \param[in] s: the three semi-axis lengths, in the body frame
     * \param[in] r: the orientation of the semi-axes, in the body frame
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed
     * ellipsoid
     */
    EllipsoidRigidBody3D(Point<3> c,
                         std::array<real, 3> s,
                         RigidBodyOrientation3D r,
                         std::optional<RigidBodyMotion3D> m);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required keys are
     * `Center` and `SemiAxes` and the optional key `Motion` holds the
     * parameters of the rigid body motion; the semi-axes orientation defaults
     * to the identity
     * \warning an exception is thrown if a parameter is invalid
     */
    EllipsoidRigidBody3D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the ellipsoid at time `t`
    real distance(const Point<3>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the ellipsoid at time `t`
    Point<3> normal(const Point<3>& x, const real t) const noexcept override;
    //! \brief the Hessian of the signed distance to the ellipsoid at time `t`:
    //! `sum_i kappa_i / (1 + d kappa_i) e_i ⊗ e_i`, mapped to the global
    //! frame, where `kappa_i` and `e_i` are the principal curvatures and the
    //! principal directions of the ellipsoid at the point closest to `x` and
    //! `d` the signed distance. This is the shape operator of the parallel
    //! surface at distance `d`: it is exact for the points lying outside the
    //! ellipsoid and, for the interior points, as long as `x` does not reach
    //! a centre of curvature along the normal, an empty optional being
    //! returned otherwise. See AbstractRigidBody3D::distanceHessian
    std::optional<tfel::math::tmatrix<3, 3, real>> distanceHessian(
        const Point<3>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<3> velocity(const Point<3>& x, const real t) const noexcept override;
    //! \brief reports whether the ellipsoid carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion3D& motion) noexcept override;
    //! \brief the center of the ellipsoid, in the body frame
    Point<3> center;
    //! \brief the three semi-axis lengths, in the body frame
    std::array<real, 3> semi_axes;
    //! \brief the orientation of the semi-axes, in the body frame
    RigidBodyOrientation3D axes;
    //! \brief the rigid body motion, if the ellipsoid is moving
    std::optional<RigidBodyMotion3D> motion;
  };  // end of struct EllipsoidRigidBody3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSOIDRIGIDBODY3D_HXX */
