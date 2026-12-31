/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx
 * \brief  Base class of the three-dimensional rigid bodies on which a
 * unilateral contact can be prescribed
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY3D_HXX

#include <optional>
#include "TFEL/Math/tmatrix.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<3>

namespace mfem_mgis {

  // forward declarations
  struct RigidBodyMotion3D;

  /*!
   * \brief base class of the three-dimensional rigid bodies
   *
   * A rigid body provides, for a point `x` of the global frame and a time `t`,
   * the three quantities the contact constraint needs:
   * - the signed distance to the outer surface (positive outside the body);
   * - the outward unit normal of the outer surface;
   * - the velocity of the body material point at the contact (needed by the
   *   future friction models).
   *
   * The distance and the normal are evaluated at the point of the outer
   * surface closest to `x`; for a plane and a sphere this coincides with the
   * evaluation at `x`, for an ellipsoid it does not.
   *
   * \note this is the three-dimensional family; the two-dimensional family is
   * described by AbstractRigidBody2D. The two families are disjoint: there is
   * no common (templated) base.
   */
  struct MFEM_MGIS_EXPORT AbstractRigidBody3D {
    virtual ~AbstractRigidBody3D() noexcept = default;
    //! \brief signed distance from the point `x` to the outer surface at time
    //! `t`; positive as long as `x` does not penetrate the body
    [[nodiscard]] virtual real distance(const Point<3>& x,
                                        real t) const noexcept = 0;
    //! \brief outward unit normal of the outer surface at the point closest to
    //! `x`, at time `t`
    [[nodiscard]] virtual Point<3> normal(const Point<3>& x,
                                          real t) const noexcept = 0;
    //! \brief Hessian of the signed distance to the outer surface at the point
    //! `x`, at time `t`: the linearization of the outward unit normal with
    //! respect to `x`, which drives the curvature term of the consistent
    //! linearization of the contact constraint, see
    //! RigidBodyUnilateralContact. An empty optional is returned when the
    //! curvature vanishes (flat bodies) or is not available (edges and corners
    //! of the bodies built from a mesh). In the second case, the linearization
    //! of the contact constraint is incomplete (quasi-Newton): the contact
    //! normal still follows the deformed position of the nodes, but the
    //! iterations converge linearly, or diverge if the surface is concave
    [[nodiscard]] virtual std::optional<tfel::math::tmatrix<3, 3, real>>
    distanceHessian(const Point<3>& x, real t) const noexcept = 0;
    //! \brief velocity of the body material point at the contact, at time `t`
    [[nodiscard]] virtual Point<3> velocity(const Point<3>& x,
                                            real t) const noexcept = 0;
    //! \brief declares whether the body carries a prescribed rigid-body
    //! motion. The slip of the friction models is relative to the body: its
    //! velocity is not evaluated when there is no motion
    virtual bool hasMotion() const noexcept = 0;
    /*!
     * \brief set the rigid body motion
     * \param[in, out] ctx: execution context
     * \param[in] motion: the motion to apply to the body
     * \return true on success, false on failure
     * \note this method makes it possible to define the motion after the
     * construction of the body; it is how the bodies built by the body
     * factory are given their motion. It fails and a message is registered
     * in the context if the body cannot carry a motion
     */
    virtual bool addMotion(Context& ctx,
                           const RigidBodyMotion3D& motion) noexcept = 0;
    /*!
     * \brief get the number of motions added to this rigid body
     * \return the number of motions successfully added since the construction
     * of the body
     * \note the value is monotonically increasing. A constraint which froze
     * data depending on the motion of the body, such as the contact normal of
     * RigidBodyUnilateralContact, compares this value to detect that the
     * motion has changed and to refresh the frozen data
     */
    [[nodiscard]] size_type motionVersion() const noexcept {
      return this->motion_version;
    }

   protected:
    //! \brief number of motions added to the body, see motionVersion
    size_type motion_version = 0;

   public:
  };  // end of struct AbstractRigidBody3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY3D_HXX */
