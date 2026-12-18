/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx
 * \brief  a rigid body of arbitrary shape in two dimensions, defined by an
 * implicit surface
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX

#include <functional>

#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body of arbitrary shape defined by an implicit surface
   *
   * Two-dimensional counterpart of GeneralRigidBody3D. The outer surface is
   * the zero level set of the user-provided function `f(x, t) = 0`, and
   * `surface_gradient` returns its spatial gradient. The signed distance and
   * the outward normal are the linearised distance along the normal:
   *
   * ```
   * d(x, t)  = f(x, t) / |surface_gradient(x, t)|
   * n(x, t)  = surface_gradient(x, t) / |surface_gradient(x, t)|
   * ```
   *
   * The surface carries no separate rigid-body motion: its evolution is already
   * encoded in the time dependence of `f`. Hence `hasMotion()` is false and the
   * velocity vanishes; the friction models must not rely on a rigid-body
   * velocity for this body.
   *
   * \warning the sign of `d` follows the orientation chosen by the user for
   * `f`; `f` must be positive on the side where the elastic body lies.
   */
  struct MFEM_MGIS_EXPORT GeneralRigidBody2D : public AbstractRigidBody2D {
    /*!
     * \brief constructor
     * \param[in] f: the implicit function defining the outer surface,
     * `f(x, t) = 0`
     * \param[in] grad_f: the spatial gradient of `f`
     */
    GeneralRigidBody2D(std::function<real(const Point<2>&, real)> f,
                       std::function<Point<2>(const Point<2>&, real)> grad_f);
    //! \brief signed distance from `x` to the surface at time `t`
    real distance(const Point<2>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the surface at time `t`
    Point<2> normal(const Point<2>& x, const real t) const noexcept override;
    //! \brief velocity: vanishes, this body carries no rigid-body motion
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override;
    //! \brief false: this body carries no rigid-body motion
    bool hasMotion() const noexcept override;
    //! \brief the implicit function defining the outer surface, `f(x, t) = 0`
    std::function<real(const Point<2>&, real)> surface_function;
    //! \brief the spatial gradient of the implicit function
    std::function<Point<2>(const Point<2>&, real)> surface_gradient;
  };  // end of struct GeneralRigidBody2D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_GENERALRIGIDBODY2D_HXX */