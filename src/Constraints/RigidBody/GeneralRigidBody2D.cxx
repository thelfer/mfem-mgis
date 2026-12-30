/*!
 * \file   src/Constraints/RigidBody/GeneralRigidBody2D.cxx
 * \brief  implementation of GeneralRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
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

  std::optional<tfel::math::tmatrix<2, 2, real>>
  GeneralRigidBody2D::distanceHessian(const Point<2>& x,
                                      const real t) const noexcept {
    // the step is relative to the coordinates, whose round-off errors limit
    // the precision of the differences
    auto length = std::abs(this->distance(x, t));
    for (auto i = 0; i != 2; ++i) {
      length = std::max(length, std::abs(x[i]));
    }
    const auto eps = 1e-7 * length;
    const Point<2> n = this->normal(x, t);
    if (!(eps > 0) || !std::isfinite(norm(n))) {
      return std::nullopt;
    }
    // gradient of the normal
    auto g = tfel::math::tmatrix<2, 2, real>{};
    for (auto j = 0; j != 2; ++j) {
      auto xp = x;
      auto xm = x;
      xp[j] += eps;
      xm[j] -= eps;
      const Point<2> dn = this->normal(xp, t) - this->normal(xm, t);
      for (auto i = 0; i != 2; ++i) {
        g(i, j) = dn[i] / (2 * eps);
        if (!std::isfinite(g(i, j))) {
          return std::nullopt;
        }
      }
    }
    // P . sym(g) . P, P = I - n x n being the projection onto the tangent plane
    auto p = tfel::math::tmatrix<2, 2, real>{};
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        p(i, j) = ((i == j) ? 1.0 : 0.0) - n[i] * n[j];
      }
    }
    auto h = tfel::math::tmatrix<2, 2, real>{};
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        h(i, j) = 0.0;
        for (auto k = 0; k != 2; ++k) {
          for (auto l = 0; l != 2; ++l) {
            h(i, j) += p(i, k) * (g(k, l) + g(l, k)) * p(l, j) / 2;
          }
        }
      }
    }
    return h;
  }  // end of GeneralRigidBody2D::distanceHessian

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
