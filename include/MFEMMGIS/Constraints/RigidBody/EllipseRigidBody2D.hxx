/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx
 * \brief  an elliptical rigid body in two dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSERIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSERIGIDBODY2D_HXX

#include <array>
#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is an ellipse
   *
   * Two-dimensional counterpart of EllipsoidRigidBody3D. The ellipse is given,
   * in the body frame, by its `center`, the two semi-axis lengths `semi_axes`
   * and the orientation `axes` whose columns are the semi-axis directions; the
   * motion places it in the global frame. The signed distance and the outward
   * normal are derived from the closest point of the ellipse to the query
   * point, which requires an iterative solve (the ellipse is curved and has no
   * closed-form distance):
   *
   * ```
   * d(x, t)  = signed distance from toLocal(x, t) to the ellipse
   * n(x, t)  = orientation(t) . axes . normal_at_closest_point
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the ellipse is fixed, but it keeps the
   * orientation `axes`.
   *
   * \note unlike the line and the circle, here the normal is evaluated at the
   * point of the ellipse closest to `x`, not at `x` itself.
   */
  struct MFEM_MGIS_EXPORT EllipseRigidBody2D : public AbstractRigidBody2D {
    /*!
     * \brief named arguments of the ellipse
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief the center of the ellipse, in the body frame
      Point<2> center;
      //! \brief the two semi-axis lengths, in the body frame
      std::array<real, 2> semi_axes;
      //! \brief the orientation of the semi-axes, in the body frame
      RigidBodyOrientation2D axes;
      //! \brief the rigid body motion; \c std::nullopt for a fixed ellipse
      std::optional<RigidBodyMotion2D> motion;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    EllipseRigidBody2D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] c: the center of the ellipse, in the body frame
     * \param[in] s: the two semi-axis lengths, in the body frame
     * \param[in] r: the orientation of the semi-axes, in the body frame
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed ellipse
     */
    EllipseRigidBody2D(Point<2> c,
                       std::array<real, 2> s,
                       RigidBodyOrientation2D r,
                       std::optional<RigidBodyMotion2D> m);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required keys are
     * `Center` and `SemiAxes` and the optional key `Motion` holds the
     * parameters of the rigid body motion; the semi-axes orientation defaults
     * to the identity
     * \warning an exception is thrown if a parameter is invalid
     */
    EllipseRigidBody2D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the ellipse at time `t`
    real distance(const Point<2>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the ellipse at time `t`
    Point<2> normal(const Point<2>& x, const real t) const noexcept override;
    //! \brief the Hessian of the signed distance to the ellipse at time `t`:
    //! `kappa / (1 + d kappa) e ⊗ e`, mapped to the global frame, where
    //! `kappa` is the curvature of the ellipse at the point `q` closest to
    //! `x`, `e` the unit tangent there and `d` the signed distance. This is
    //! the shape operator of the parallel surface at distance `d`: it is
    //! exact for the points lying outside the ellipse and, for the interior
    //! points, as long as `x` does not reach the centre of curvature along
    //! the normal, an empty optional being returned otherwise. See
    //! AbstractRigidBody2D::distanceHessian
    std::optional<tfel::math::tmatrix<2, 2, real>> distanceHessian(
        const Point<2>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override;
    //! \brief reports whether the ellipse carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion2D& motion) noexcept override;
    //! \brief the center of the ellipse, in the body frame
    Point<2> center;
    //! \brief the two semi-axis lengths, in the body frame
    std::array<real, 2> semi_axes;
    //! \brief the orientation of the semi-axes, in the body frame
    RigidBodyOrientation2D axes;
    //! \brief the rigid body motion, if the ellipse is moving
    std::optional<RigidBodyMotion2D> motion;
  };  // end of struct EllipseRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ELLIPSERIGIDBODY2D_HXX */
