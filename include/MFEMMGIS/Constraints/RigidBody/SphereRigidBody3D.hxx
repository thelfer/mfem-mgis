/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx
 * \brief  a spherical rigid body in three dimensions
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_SPHERERIGIDBODY3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_SPHERERIGIDBODY3D_HXX

#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is a sphere
   *
   * The sphere is given, in the body frame, by its `center` and its `radius`;
   * the motion places it in the global frame. Writing `x_l = toLocal(x, t)`,
   * the signed distance and the outward normal are:
   *
   * ```
   * d(x, t)  = |x_l - center| - radius
   * n(x, t)  = orientation(t) . (x_l - center) / |x_l - center|
   * v(x, t)  = motion.velocity(x, t)
   * ```
   *
   * When no motion is provided the sphere is fixed: its body frame coincides
   * with the global frame and its velocity vanishes.
   *
   * \note the normal is evaluated at the point of the sphere closest to `x`;
   * for a sphere this is the radial direction.
   */
  struct MFEM_MGIS_EXPORT SphereRigidBody3D : public AbstractRigidBody3D {
    /*!
     * \brief named arguments of the sphere
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief the center of the sphere, in the body frame
      Point<3> center;
      //! \brief the radius of the sphere
      real radius;
      //! \brief the rigid body motion; \c std::nullopt for a fixed sphere
      std::optional<RigidBodyMotion3D> motion;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     */
    SphereRigidBody3D(Arguments args);
    /*!
     * \brief constructor
     * \param[in] c: the center of the sphere, in the body frame
     * \param[in] r: the radius of the sphere
     * \param[in] m: the rigid body motion; \c std::nullopt for a fixed sphere
     */
    SphereRigidBody3D(Point<3> c, real r, std::optional<RigidBodyMotion3D> m);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required keys are
     * `Center` and `Radius`; the optional key `Motion` holds the parameters
     * of the rigid body motion
     * \warning an exception is thrown if a parameter is invalid
     */
    SphereRigidBody3D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the sphere at time `t`
    real distance(const Point<3>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the sphere at time `t`
    Point<3> normal(const Point<3>& x, const real t) const noexcept override;
    //! \brief the Hessian of the signed distance to the sphere at time `t`:
    //! `(I - n ⊗ n) / |x_l - center|`, where `n` is the outward unit normal of
    //! the sphere at `x` and `x_l` is `x` in the body frame; on the outer
    //! surface `|x_l - center|` is the radius. See
    //! AbstractRigidBody3D::distanceHessian. An empty optional is returned at
    //! the centre of the sphere, where the normal is undefined
    std::optional<tfel::math::tmatrix<3, 3, real>> distanceHessian(
        const Point<3>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<3> velocity(const Point<3>& x, const real t) const noexcept override;
    //! \brief reports whether the sphere carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion3D& motion) noexcept override;
    //! \brief the center of the sphere, in the body frame
    Point<3> center;
    //! \brief the radius of the sphere
    real radius;
    //! \brief the rigid body motion, if the sphere is moving
    std::optional<RigidBodyMotion3D> motion;
  };  // end of struct SphereRigidBody3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_SPHERERIGIDBODY3D_HXX */
