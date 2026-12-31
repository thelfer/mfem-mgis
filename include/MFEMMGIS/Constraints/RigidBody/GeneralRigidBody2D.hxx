/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx
 * \brief  a rigid body of arbitrary shape in two dimensions, defined by an
 * implicit surface
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX

#include <functional>
#include <optional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body of arbitrary shape defined by an implicit surface
   *
   * Two-dimensional counterpart of GeneralRigidBody3D. The outer surface is
   * the zero level set of the user-provided function `f(x) = 0`, and
   * `surface_gradient` returns its spatial gradient. The signed distance and
   * the outward normal are the linearised distance along the normal:
   *
   * ```
   * d(x, t)  = f(x) / |surface_gradient(x)|
   * n(x, t)  = surface_gradient(x) / |surface_gradient(x)|
   * ```
   *
   * This body can be built in two ways:
   *
   * - from an implicit surface which does not depend on the time, with the
   *   constructors taking `f(x)` and `surface_gradient(x)`. The body can
   *   then be given a rigid-body motion with the `addMotion` method: the
   *   surface is expressed in the body frame, and the motion places the
   *   body frame in the global frame, as for the analytic bodies. The
   *   distance and the normal are then computed at
   *   `motion.toLocal(x, t)`, the normal being rotated by the orientation
   *   of the motion, and `hasMotion()` is true;
   * - from an implicit surface which may depend on the time, with the
   *   constructors taking `f(x, t)` and `surface_gradient(x, t)`. The
   *   evolution of the surface is then encoded in the time dependence of
   *   `f`, hence a rigid-body motion cannot be added: `addMotion` fails and
   *   a message is registered in the context, `hasMotion()` is false and the
   *   velocity vanishes. The friction models must not rely on a rigid-body
   *   velocity for this body.
   *
   * \warning the sign of `d` follows the orientation chosen by the user for
   * `f`; `f` must be positive on the side where the elastic body lies.
   */
  struct MFEM_MGIS_EXPORT GeneralRigidBody2D : public AbstractRigidBody2D {
    /*!
     * \brief constructor, for an implicit surface depending on the time
     * \param[in] f: the implicit function defining the outer surface,
     * `f(x, t) = 0`
     * \param[in] grad_f: the spatial gradient of `f`
     * \warning no rigid-body motion can be added to this body: the evolution
     * of the surface is encoded in the time dependence of `f`, see
     * `addMotion`
     */
    GeneralRigidBody2D(std::function<real(const Point<2>&, real)> f,
                       std::function<Point<2>(const Point<2>&, real)> grad_f);
    /*!
     * \brief constructor, for an implicit surface independent of the time
     * \param[in] f: the implicit function defining the outer surface,
     * `f(x) = 0`
     * \param[in] grad_f: the spatial gradient of `f`
     * \note a rigid-body motion can be added to this body with `addMotion`
     */
    GeneralRigidBody2D(std::function<real(const Point<2>&)> f,
                       std::function<Point<2>(const Point<2>&)> grad_f);
    //! \brief signed distance from `x` to the surface at time `t`
    real distance(const Point<2>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the surface at time `t`
    Point<2> normal(const Point<2>& x, const real t) const noexcept override;
    //! \brief curvature of the surface at `x`, at time `t`: central finite
    //! differences of the normal, projected onto the tangent plane, the
    //! Hessian of the implicit function not being provided by the user. See
    //! AbstractRigidBody2D::distanceHessian
    std::optional<tfel::math::tmatrix<2, 2, real>> distanceHessian(
        const Point<2>& x, const real t) const noexcept override;
    /*!
     * \brief velocity of the body material point at the contact at time `t`
     * \note the velocity vanishes while the body carries no motion
     */
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override;
    //! \brief reports whether the body carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept override;
    /*!
     * \brief set the rigid body motion
     * \param[in, out] ctx: execution context
     * \param[in] motion: the motion to apply to the body
     * \return true on success, false on failure
     * \warning this method only works if the body is built by an implicit
     * surface which does not depend on the time; if the implicit surface
     * depends on the time, a message is registered in the context and false
     * is returned, since the evolution of the surface is then already
     * encoded in the time dependence of the implicit function
     */
    bool addMotion(Context& ctx,
                   const RigidBodyMotion2D& motion) noexcept override;
    //! \brief the implicit function defining the outer surface, `f(x, t) = 0`
    std::function<real(const Point<2>&, real)> surface_function;
    //! \brief the spatial gradient of the implicit function
    std::function<Point<2>(const Point<2>&, real)> surface_gradient;
    //! \brief the rigid body motion, if the body is moving
    std::optional<RigidBodyMotion2D> motion;

   private:
    //! \brief whether the implicit surface depends on the time
    bool time_dependent;
  };  // end of struct GeneralRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX */
