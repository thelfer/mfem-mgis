/*!
 * \file   src/Constraints/RigidBody/ClosestPointOnEllipsoid.hxx
 * \brief  closest point of an ellipse (2D) or of an ellipsoid (3D)
 * \author Tristan Chenaille
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CLOSESTPOINTONELLIPSOID_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CLOSESTPOINTONELLIPSOID_HXX

#include <array>
#include <cmath>
#include <numeric>
#include <algorithm>
#include "TFEL/Math/General/IEEE754.hxx"
#include "MFEMMGIS/Geometry.hxx"

namespace mfem_mgis {

  /*!
   * \brief closest point, in the principal frame of the ellipsoid
   * `sum (X_i / a_i)^2 = 1`, of the point `p`
   *
   * The closest point `q` is such that `p - q` is aligned with the normal,
   * hence `q_i = a_i^2 p_i / (s + a_i^2 - a_min^2)`, where `s` is the positive
   * solution of `sum (a_i p_i / (s + a_i^2 - a_min^2))^2 = 1`. This holds
   * inside and outside the ellipsoid. The sum decreases with `s`, so the
   * equation is solved by bisection.
   *
   * The equation has no solution for the inner points close to the center and
   * which have no component along the smallest axis. Then `s = 0` and the
   * component of `q` along this axis is given by the equation of the
   * ellipsoid.
   * \param[in] p: query point, principal frame
   * \param[in] a: the semi-axis lengths
   * \return the closest point, principal frame
   */
  template <size_type N>
  [[nodiscard]] Point<N> computeClosestPointOnEllipsoid(
      const Point<N>& p, const std::array<real, N>& a) noexcept {
    const auto k = std::min_element(a.begin(), a.end()) - a.begin();
    // NOTE: this form of `a_i^2 - a_min^2` is exactly null if `a_i = a_min`,
    // even if the compiler contracts the floating-point operations
    const auto delta = [&a, k](const size_type i) {
      return (a[i] - a[k]) * (a[i] + a[k]);
    };
    // the null components are skipped, as `s + delta(i)` may vanish
    const auto is_null = [&p](const size_type i) {
      return tfel::math::ieee754::fpclassify(p[i]) == FP_ZERO;
    };
    const auto level = [&](const real s) {
      auto r = real{};
      for (size_type i = 0; i != N; ++i) {
        if (!is_null(i)) {
          const auto u = a[i] * p[i] / (s + delta(i));
          r += u * u;
        }
      }
      return r;
    };
    // bounds of the solution: none of the terms of the sum is greater than 1
    // at the solution, and the sum is lower than 1 at the upper bound
    auto lower = real{};
    auto upper = real{};
    for (size_type i = 0; i != N; ++i) {
      lower = std::max(lower, a[i] * std::abs(p[i]) - delta(i));
      upper = std::hypot(upper, a[i] * p[i]);
    }
    auto q = Point<N>{};
    if ((!(lower > 0.0)) && (level(0.0) < 1.0)) {
      for (size_type i = 0; i != N; ++i) {
        q[i] = is_null(i) ? 0.0 : a[i] * a[i] * p[i] / delta(i);
      }
      q[k] = a[k] * std::sqrt(1.0 - level(0.0));
      return q;
    }
    // the bisection is stopped at a tolerance relative to the solution, whose
    // order of magnitude is the square of the smallest semi-axis for a point
    // close to the surface and which may be much smaller for an inner point: an
    // absolute tolerance would be wrong for the small bodies
    constexpr auto bracket_tolerance = real{1e-15};
    for (auto s = std::midpoint(lower, upper);
         (lower < s) && (s < upper) &&
         ((upper - lower) > bracket_tolerance * upper);
         s = std::midpoint(lower, upper)) {
      if (level(s) > 1.0) {
        lower = s;
      } else {
        upper = s;
      }
    }
    for (size_type i = 0; i != N; ++i) {
      q[i] = is_null(i) ? 0.0 : a[i] * a[i] * p[i] / (upper + delta(i));
    }
    return q;
  }  // end of computeClosestPointOnEllipsoid

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_CLOSESTPOINTONELLIPSOID_HXX */
