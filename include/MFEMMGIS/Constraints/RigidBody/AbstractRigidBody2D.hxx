/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx
 * \brief  Base class of the two-dimensional rigid bodies on which a
 * unilateral contact can be prescribed
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX

#include <optional>
#include "TFEL/Math/tmatrix.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<2>

namespace mfem_mgis {

  // forward declarations
  struct RigidBodyMotion2D;

  /*!
   * \brief base class of the two-dimensional rigid bodies
   *
   * Two-dimensional counterpart of AbstractRigidBody3D: it provides, for a
   * point `x` of the global frame and a time `t`, the signed distance to the
   * outer surface, the outward unit normal and the velocity of the body
   * material point at the contact. The distance and the normal are evaluated
   * at the point of the outer surface closest to `x`.
   *
   * \note this is the two-dimensional family; the three-dimensional family is
   * described by AbstractRigidBody3D. The two families are disjoint: there is
   * no common (templated) base.
   */
  struct MFEM_MGIS_EXPORT AbstractRigidBody2D {
    virtual ~AbstractRigidBody2D() noexcept = default;
    //! \brief signed distance from the point `x` to the outer surface at time
    //! `t`; positive as long as `x` does not penetrate the body
    [[nodiscard]] virtual real distance(const Point<2>& x,
                                        real t) const noexcept = 0;
    //! \brief outward unit normal of the outer surface at the point closest to
    //! `x`, at time `t`
    [[nodiscard]] virtual Point<2> normal(const Point<2>& x,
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
    [[nodiscard]] virtual std::optional<tfel::math::tmatrix<2, 2, real>>
    distanceHessian(const Point<2>& x, real t) const noexcept = 0;
    //! \brief velocity of the body material point at the contact, at time `t`
    [[nodiscard]] virtual Point<2> velocity(const Point<2>& x,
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
                           const RigidBodyMotion2D& motion) noexcept = 0;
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
  };  // end of struct AbstractRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_ABSTRACTRIGIDBODY2D_HXX */
