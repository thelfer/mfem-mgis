/*!
 * \file   src/Constraints/RigidBody/GeneralRigidBody2D.cxx
 * \brief  implementation of GeneralRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include <limits>
#include <string>
#include <tuple>
#include <utility>

#include "MGIS/InvalidResult.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"

namespace mfem_mgis {

  namespace {
    //! \brief checks that a user provided function is not empty: an empty
    //! function would only fail at evaluation time, with a misleading error,
    //! see the L6 audit finding
    template <typename F>
    static F checkSurfaceFunction(F&& f, const std::string& n) {
      if (!f) {
        raise(n + " must not be empty");
      }
      return std::move(f);
    }
  }  // namespace

  GeneralRigidBody2D::GeneralRigidBody2D(
      std::function<real(const Point<2>&, real)> f,
      std::function<Point<2>(const Point<2>&, real)> grad_f)
      : surface_function(checkSurfaceFunction(std::move(f),
                                              "the signed distance function")),
        surface_gradient(checkSurfaceFunction(
            std::move(grad_f),
            "the gradient of the signed distance function")),
        motion(std::nullopt),
        time_dependent(true) {}

  GeneralRigidBody2D::GeneralRigidBody2D(
      std::function<real(const Point<2>&)> f,
      std::function<Point<2>(const Point<2>&)> grad_f)
      : surface_function([f = checkSurfaceFunction(
                              std::move(f), "the signed distance function")](
                             const Point<2>& x, const real) { return f(x); }),
        surface_gradient(
            [grad_f = checkSurfaceFunction(
                std::move(grad_f),
                "the gradient of the signed distance function")](
                const Point<2>& x, const real) { return grad_f(x); }),
        motion(std::nullopt),
        time_dependent(false) {}

  // NOTE: the functions provided by the user may throw. The distance and the
  // normal are then not finite, which is reported by the contact constraint.
  // The signed distance and the normal are also not defined where the gradient
  // of the implicit function vanishes: NaN is returned in that case, which the
  // consumers of these methods detect, see finding 5.4 of the audit of the
  // RigidBodyContact code
  real GeneralRigidBody2D::distance(const Point<2>& x,
                                    const real t) const noexcept {
    try {
      const Point<2> y = isValid(motion) ? motion->toLocal(x, t) : x;
      const Point<2> g = surface_gradient(y, t);
      const auto g_norm = norm(g);
      if (!(g_norm > 0.0)) {
        return std::numeric_limits<real>::quiet_NaN();
      }
      return surface_function(y, t) / g_norm;
    } catch (...) {
      return std::numeric_limits<real>::quiet_NaN();
    }
  }

  Point<2> GeneralRigidBody2D::normal(const Point<2>& x,
                                      const real t) const noexcept {
    try {
      const Point<2> y = isValid(motion) ? motion->toLocal(x, t) : x;
      const Point<2> g = surface_gradient(y, t);
      const auto g_norm = norm(g);
      if (!(g_norm > 0.0)) {
        constexpr auto nan = std::numeric_limits<real>::quiet_NaN();
        return tfel::math::makeTVector2D(nan, nan);
      }
      const Point<2> n = g / g_norm;
      if (isValid(motion)) {
        return motion->orientation(t) * n;
      }
      return n;
    } catch (...) {
      constexpr auto nan = std::numeric_limits<real>::quiet_NaN();
      return tfel::math::makeTVector2D(nan, nan);
    }
  }

  Point<2> GeneralRigidBody2D::velocity(const Point<2>& x,
                                        const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool GeneralRigidBody2D::hasMotion() const noexcept {
    return isValid(motion);
  }

  bool GeneralRigidBody2D::addMotion(Context& ctx,
                                     const RigidBodyMotion2D& m) noexcept {
    if (this->time_dependent) {
      std::ignore = ctx.registerErrorMessage(
          "GeneralRigidBody2D::addMotion: the implicit surface of this rigid "
          "body depends on the time; a rigid-body motion can only be added to "
          "a rigid body built by an implicit surface which does not depend on "
          "the time, since the evolution of the surface is then already "
          "encoded in the time dependence of the implicit function");
      return false;
    }
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
