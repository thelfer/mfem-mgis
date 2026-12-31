/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx
 * \brief  a circular rigid body in two dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CIRCLERIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CIRCLERIGIDBODY2D_HXX

#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is a circle
   *
   * Two-dimensional counterpart of SphereRigidBody3D. The circle is given, in
   * the body frame, by its `center` and its `radius`; the motion places it in
   * the global frame. Writing `x_l = toLocal(x, t)`, the signed distance and
   * the outward normal are:
   *
   * ```
   * d(x, t)  = |x_l - center| - radius
   * n(x, t)  = orientation(t) . (x_l - center) / |x_l - center|
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the circle is fixed: its body frame coincides
   * with the global frame and its velocity vanishes.
   *
   * \note the normal is evaluated at the point of the circle closest to `x`;
   * for a circle this is the radial direction.
   */
  struct MFEM_MGIS_EXPORT CircleRigidBody2D : public AbstractRigidBody2D {
    /*!
     * \brief named arguments of the circle
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief the center of the circle, in the body frame
      Point<2> center;
      //! \brief the radius of the circle
      real radius;
      //! \brief the rigid body motion; \c std::nullopt for a fixed circle
      std::optional<RigidBodyMotion2D> motion;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    CircleRigidBody2D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] c: the center of the circle, in the body frame
     * \param[in] r: the radius of the circle
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed circle
     */
    CircleRigidBody2D(Point<2> c, real r, std::optional<RigidBodyMotion2D> m);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required keys are
     * `Center` and `Radius`; the optional key `Motion` holds the parameters
     * of the rigid body motion
     * \warning an exception is thrown if a parameter is invalid
     */
    CircleRigidBody2D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the circle at time `t`
    real distance(const Point<2>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the circle at time `t`
    Point<2> normal(const Point<2>& x, const real t) const noexcept override;
    //! \brief the Hessian of the signed distance to the circle at time `t`:
    //! `(I - n ⊗ n) / |x_l - center|`, where `n` is the outward unit normal of
    //! the circle at `x` and `x_l` is `x` in the body frame; on the outer
    //! surface `|x_l - center|` is the radius. See
    //! AbstractRigidBody2D::distanceHessian. An empty optional is returned at
    //! the centre of the circle, where the normal is undefined
    std::optional<tfel::math::tmatrix<2, 2, real>> distanceHessian(
        const Point<2>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override;
    //! \brief reports whether the circle carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion2D& motion) noexcept override;
    //! \brief the center of the circle, in the body frame
    Point<2> center;
    //! \brief the radius of the circle
    real radius;
    //! \brief the rigid body motion, if the circle is moving
    std::optional<RigidBodyMotion2D> motion;
  };  // end of struct CircleRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CIRCLERIGIDBODY2D_HXX */
