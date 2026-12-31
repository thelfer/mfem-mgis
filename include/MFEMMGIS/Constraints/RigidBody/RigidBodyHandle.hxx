/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx
 * \brief  a type-erased handle over a two- or three-dimensional rigid body
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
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
   * RigidBodyUnilateralContact or MeshDiscretization — hold either of them
   * behind a single interface, so the contact logic is written once. The
   * active family is chosen once, from the mesh dimension; the
   * distance/normal/velocity operations are then selected by overload
   * resolution on the point size, which avoids any template.
   *
   * \note the handle shares the body it wraps: copies of a handle refer to
   * the same body, so a body registered in a mesh discretization and
   * retrieved with MeshDiscretization::getRigidBody can be given a motion
   * with addMotion, which is seen by every other copy of the handle.
   */
  struct MFEM_MGIS_EXPORT RigidBodyHandle {
    /*!
     * \brief constructor wrapping a two-dimensional rigid body
     * \param[in] b: the body to wrap
     * \throws std::runtime_error if `b` is null
     */
    RigidBodyHandle(std::unique_ptr<AbstractRigidBody2D> b);
    /*!
     * \brief constructor wrapping a three-dimensional rigid body
     * \param[in] b: the body to wrap
     * \throws std::runtime_error if `b` is null
     */
    RigidBodyHandle(std::unique_ptr<AbstractRigidBody3D> b);
    //! \brief reports whether the wrapped body carries a rigid-body motion
    [[nodiscard]] bool hasMotion() const noexcept;
    /*!
     * \brief set the rigid body motion of the wrapped body
     * \param[in, out] ctx: execution context
     * \param[in] motion: the motion to apply to the wrapped two-dimensional
     * body
     * \return true on success
     * \note this is the way the bodies built by the body factory are given
     * their motion; it fails and a message is registered in the context if
     * the wrapped body cannot carry a motion, which is the case of
     * GeneralRigidBody2D built by an implicit surface depending on the time
     */
    bool addMotion(Context& ctx, const RigidBodyMotion2D& motion) noexcept;
    /*!
     * \brief set the rigid body motion of the wrapped body
     * \param[in, out] ctx: execution context
     * \param[in] motion: the motion to apply to the wrapped three-dimensional
     * body
     * \return true on success
     * \note this is the way the bodies built by the body factory are given
     * their motion; it fails and a message is registered in the context if
     * the wrapped body cannot carry a motion, which is the case of
     * GeneralRigidBody3D built by an implicit surface depending on the time
     */
    bool addMotion(Context& ctx, const RigidBodyMotion3D& motion) noexcept;
    //! \brief spatial dimension of the wrapped body (2 or 3)
    [[nodiscard]] size_type dimension() const noexcept;
    /*!
     * \brief get the number of motions added to the wrapped body
     * \return the number of motions successfully added since the construction
     * of the wrapped body
     * \see AbstractRigidBody2D::motionVersion
     */
    [[nodiscard]] size_type motionVersion() const noexcept;
    /*!
     * \brief signed distance from `x` to the outer surface at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: an infinite distance is returned, meaning that
     * the point is infinitely far from the outer surface, see the M7 audit
     * finding
     */
    [[nodiscard]] real distance(const Point<2>& x, real t) const noexcept;
    /*!
     * \brief signed distance from `x` to the outer surface at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: an infinite distance is returned, meaning that
     * the point is infinitely far from the outer surface, see the M7 audit
     * finding
     */
    [[nodiscard]] real distance(const Point<3>& x, real t) const noexcept;
    /*!
     * \brief outward unit normal at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: a null vector is returned, which the consumers
     * of this method detect, see the M7 audit finding
     */
    [[nodiscard]] Point<2> normal(const Point<2>& x, real t) const noexcept;
    /*!
     * \brief outward unit normal at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: a null vector is returned, which the consumers
     * of this method detect, see the M7 audit finding
     */
    [[nodiscard]] Point<3> normal(const Point<3>& x, real t) const noexcept;
    /*!
     * \brief the Hessian of the signed distance to the outer surface at time
     * `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: an empty optional is returned, meaning that the
     * curvature is not available, see the M7 audit finding
     */
    [[nodiscard]] std::optional<tfel::math::tmatrix<2, 2, real>>
    distanceHessian(const Point<2>& x, real t) const noexcept;
    /*!
     * \brief the Hessian of the signed distance to the outer surface at time
     * `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: an empty optional is returned, meaning that the
     * curvature is not available, see the M7 audit finding
     */
    [[nodiscard]] std::optional<tfel::math::tmatrix<3, 3, real>>
    distanceHessian(const Point<3>& x, real t) const noexcept;
    /*!
     * \brief velocity of the body material point at the contact at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: a null vector is returned, meaning that the body
     * material point does not move, see the M7 audit finding
     */
    [[nodiscard]] Point<2> velocity(const Point<2>& x, real t) const noexcept;
    /*!
     * \brief velocity of the body material point at the contact at time `t`
     * \note when the handle wraps a body of the other family, the overload
     * cannot be dispatched: a null vector is returned, meaning that the body
     * material point does not move, see the M7 audit finding
     */
    [[nodiscard]] Point<3> velocity(const Point<3>& x, real t) const noexcept;

   private:
    //! the wrapped body, of the family selected at construction
    std::variant<std::shared_ptr<AbstractRigidBody2D>,
                 std::shared_ptr<AbstractRigidBody3D>>
        body;
  };  // end of struct RigidBodyHandle

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYHANDLE_HXX */
