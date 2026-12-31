/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/MeshFacets.ixx
 * \brief  This file implements the methods of the `MeshFacetTree` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_IXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_IXX

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <map>
#include <numeric>
#include <tuple>
#include <utility>
#include "MGIS/Raise.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief squared distance from a point to an axis-aligned bounding box
     * \param[in] x: the point
     * \param[in] lower: lower bound of the bounding box
     * \param[in] upper: upper bound of the bounding box
     * \param[in] dimension: spatial dimension
     * \return the squared distance from `x` to the bounding box, zero if the
     * point lies within the bounding box
     */
    template <typename Point>
    real squaredBoxDistance(const Point& x,
                            const Point& lower,
                            const Point& upper,
                            const size_type dimension) noexcept {
      auto d2 = real{};
      for (size_type d = 0; d != dimension; ++d) {
        if (x[d] < lower[d]) {
          const auto t = lower[d] - x[d];
          d2 += t * t;
        } else if (x[d] > upper[d]) {
          const auto t = x[d] - upper[d];
          d2 += t * t;
        }
      }
      return d2;
    }

  }  // namespace

  template <typename Facet>
  void MeshFacetTree<Facet>::build(const std::vector<Facet>& facets,
                                   const real smoothing_angle,
                                   const size_type leaf_size) {
    this->order.resize(facets.size());
    std::iota(this->order.begin(), this->order.end(), 0);
    this->nodes.clear();
    if (!facets.empty()) {
      std::ignore = this->buildNode(facets, 0, facets.size(), leaf_size);
    }
    const auto corners = this->computeAdjacency(facets);
    this->computePseudoNormals(facets, corners);
    this->nodal_normals.clear();
    this->sharp_features.clear();
    if (smoothing_angle > 0) {
      this->computeNodalNormals(facets, corners, smoothing_angle);
    }
  }  // end of MeshFacetTree::build

  template <typename Facet>
  typename MeshFacetTree<Facet>::CornersIndices
  MeshFacetTree<Facet>::computeAdjacency(const std::vector<Facet>& facets) {
    using traits = MeshFacetTraits<Facet>;
    // the corners of two neighbouring facets have the same coordinates
    auto indices = std::map<std::array<real, dimension>, int>{};
    auto corners = CornersIndices(facets.size());
    for (std::size_t i = 0; i != facets.size(); ++i) {
      for (int k = 0; k != traits::getNumberOfCorners(facets[i]); ++k) {
        const auto& p = traits::getCorner(facets[i], k);
        auto key = std::array<real, dimension>{};
        for (size_type d = 0; d != dimension; ++d) {
          key[d] = p[d];
        }
        corners[i][k] =
            indices.try_emplace(key, static_cast<int>(indices.size()))
                .first->second;
      }
    }
    this->neighbours.assign(facets.size(), {});
    if constexpr (dimension == 3) {
      const auto get_middle = [&facets](const Edge& e) {
        const auto& f = facets[e.facet];
        return traits::computeGeometry(
                   f, traits::getEdgeCoordinates(f, e.edge, 0.5))
            .point;
      };
      auto edges = std::map<std::pair<int, int>, std::vector<Edge>>{};
      for (std::size_t i = 0; i != facets.size(); ++i) {
        const auto n = traits::getNumberOfCorners(facets[i]);
        for (int k = 0; k != n; ++k) {
          const auto a = corners[i][k];
          const auto b = corners[i][(k + 1) % n];
          edges[{std::min(a, b), std::max(a, b)}].push_back(
              {.facet = static_cast<int>(i), .edge = k});
        }
      }
      for (auto& [key, l] : edges) {
        // several curved edges may join the same corners, such as the two
        // halves of a circle: they are distinguished by their middles
        while (!l.empty()) {
          const auto first = l.front();
          const auto& f = facets[first.facet];
          const auto middle = get_middle(first);
          const auto size = tfel::math::norm(
              point_type(middle - traits::getCorner(f, first.edge)));
          const auto last =
              std::stable_partition(l.begin(), l.end(), [&](const Edge& e) {
                return tfel::math::norm(point_type(get_middle(e) - middle)) <=
                       1e-6 * size;
              });
          for (auto e = l.begin(); e != last; ++e) {
            const auto next = std::next(e);
            this->neighbours[e->facet][e->edge] =
                (next == last) ? first : *next;
          }
          l.erase(l.begin(), last);
        }
      }
    }
    return corners;
  }  // end of MeshFacetTree::computeAdjacency

  template <typename Facet>
  void MeshFacetTree<Facet>::computePseudoNormals(
      const std::vector<Facet>& facets, const CornersIndices& corners) {
    using traits = MeshFacetTraits<Facet>;
    struct Corner {
      point_type normal{};
      // number of facets sharing the corner, and sum of their orientations (2D)
      int facets = 0;
      int orientation = 0;
      bool border = false;
    };
    const auto check = [](const bool b) {
      if (!b) {
        raise(
            "MeshFacetTree::build: two neighbouring facets of the surface of "
            "the rigid body do not have the same orientation");
      }
    };
    auto values = std::vector<Corner>(max_corners * facets.size());
    for (std::size_t i = 0; i != facets.size(); ++i) {
      const auto& f = facets[i];
      const auto n = traits::getNumberOfCorners(f);
      const auto side = traits::getOrientation(f);
      for (int k = 0; k != n; ++k) {
        auto& c = values[corners[i][k]];
        const auto normal =
            traits::computeNormal(f, traits::getCornerCoordinates(f, k));
        ++(c.facets);
        if constexpr (dimension == 2) {
          c.normal += normal;
          c.orientation += (k == 0) ? -side : side;
        } else {
          c.normal += traits::getCornerAngle(f, k) * normal;
          const auto next = this->neighbours[i][k];
          if ((next.facet == static_cast<int>(i)) && (next.edge == k)) {
            // the corners of a free edge belong to the border of the surface
            c.border = true;
            values[corners[i][(k + 1) % n]].border = true;
            continue;
          }
          const auto end = this->neighbours[next.facet][next.edge];
          if ((end.facet == static_cast<int>(i)) && (end.edge == k)) {
            // two facets of same orientation follow their common edge in
            // opposite directions
            const auto same_direction =
                corners[i][k] == corners[next.facet][next.edge];
            const auto next_side = traits::getOrientation(facets[next.facet]);
            check(same_direction == (side != next_side));
          }
        }
      }
    }
    if constexpr (dimension == 2) {
      for (auto& c : values) {
        check((c.facets != 2) || (c.orientation == 0));
        c.border = c.facets == 1;
      }
    }
    this->pseudo_normals.assign(facets.size(), {});
    this->averaged_normals.assign(facets.size(), {});
    for (std::size_t i = 0; i != facets.size(); ++i) {
      for (int k = 0; k != traits::getNumberOfCorners(facets[i]); ++k) {
        const auto& c = values[corners[i][k]];
        const auto l = tfel::math::norm(c.normal);
        if (l > 0) {
          this->averaged_normals[i][k] = c.normal / l;
          if (!c.border) {
            this->pseudo_normals[i][k] = c.normal / l;
          }
        }
      }
    }
  }  // end of MeshFacetTree::computePseudoNormals

  template <typename Facet>
  void MeshFacetTree<Facet>::computeNodalNormals(
      const std::vector<Facet>& facets,
      const CornersIndices& corners,
      const real smoothing_angle) {
    using traits = MeshFacetTraits<Facet>;
    constexpr const auto stride = static_cast<std::size_t>(max_corners);
    const auto c = std::cos(smoothing_angle);
    const auto normalise = [](const point_type& n, const point_type& other) {
      const auto l = tfel::math::norm(n);
      return l > 0 ? point_type(n / l) : other;
    };
    const auto get_corner_normal = [&facets](const std::size_t i, const int k) {
      return traits::computeNormal(facets[i],
                                   traits::getCornerCoordinates(facets[i], k));
    };
    this->nodal_normals.assign(facets.size(), {});
    this->sharp_features.assign(facets.size(), {});
    // the corners of the facets are gathered by a union-find: the corner k of
    // the facet i has the index (stride * i + k), and two of them are joined if
    // their facets are neighbours and if their common edge (3D) or their common
    // corner (2D) is smooth
    auto parents = std::vector<std::size_t>(stride * facets.size());
    std::iota(parents.begin(), parents.end(), std::size_t{});
    const auto find = [&parents](std::size_t i) {
      while (parents[i] != i) {
        parents[i] = parents[parents[i]];
        i = parents[i];
      }
      return i;
    };
    if constexpr (dimension == 2) {
      auto shared = std::map<int, std::vector<std::size_t>>{};
      for (std::size_t i = 0; i != facets.size(); ++i) {
        for (int k = 0; k != 2; ++k) {
          shared[corners[i][k]].push_back(stride * i + k);
        }
      }
      for (const auto& [index, l] : shared) {
        if ((l.size() == 2) &&
            ((get_corner_normal(l[0] / stride, l[0] % stride) |
              get_corner_normal(l[1] / stride, l[1] % stride)) >= c)) {
          parents[find(l[0])] = find(l[1]);
        }
      }
      for (std::size_t i = 0; i != facets.size(); ++i) {
        if (facets[i].curved) {
          this->nodal_normals[i][2] = facets[i].normal;
        }
      }
    } else {
      for (std::size_t i = 0; i != facets.size(); ++i) {
        const auto& f = facets[i];
        const auto n = traits::getNumberOfCorners(f);
        const auto get_middle_normal = [&facets](const int j, const int k) {
          return traits::computeNormal(
              facets[j], traits::getEdgeCoordinates(facets[j], k, 0.5));
        };
        for (int k = 0; k != n; ++k) {
          const auto next = this->neighbours[i][k];
          const auto normal = get_middle_normal(static_cast<int>(i), k);
          auto middle = normal;
          if ((next.facet != static_cast<int>(i)) || (next.edge != k)) {
            const auto end = this->neighbours[next.facet][next.edge];
            const auto normal2 = get_middle_normal(next.facet, next.edge);
            if ((end.facet == static_cast<int>(i)) && (end.edge == k) &&
                ((normal | normal2) >= c)) {
              middle = normalise(normal + normal2, normal);
              const auto n2 = traits::getNumberOfCorners(facets[next.facet]);
              const auto a = stride * i + k;
              const auto b = stride * i + (k + 1) % n;
              auto a2 = stride * next.facet + next.edge;
              auto b2 = stride * next.facet + (next.edge + 1) % n2;
              if (corners[i][k] != corners[next.facet][next.edge]) {
                std::swap(a2, b2);
              }
              parents[find(a)] = find(a2);
              parents[find(b)] = find(b2);
            } else {
              this->sharp_features[i][1 + max_corners + k] = true;
            }
          }
          if (f.curved) {
            this->nodal_normals[i][n + k] = middle;
          }
        }
        if (f.quad) {
          this->nodal_normals[i][8] = f.normal;
        }
      }
    }
    auto sums = std::vector<point_type>(parents.size(), point_type{});
    // group of the first facet of each corner, to find the sharp ones
    auto groups = std::map<int, std::pair<std::size_t, bool>>{};
    for (std::size_t i = 0; i != facets.size(); ++i) {
      for (int k = 0; k != traits::getNumberOfCorners(facets[i]); ++k) {
        const auto root = find(stride * i + k);
        auto w = real{1};
        if constexpr (dimension == 3) {
          w = traits::getCornerAngle(facets[i], k);
        }
        sums[root] += w * get_corner_normal(i, k);
        auto& g = groups.try_emplace(corners[i][k], root, false).first->second;
        g.second = g.second || (g.first != root);
      }
    }
    for (std::size_t i = 0; i != facets.size(); ++i) {
      for (int k = 0; k != traits::getNumberOfCorners(facets[i]); ++k) {
        this->nodal_normals[i][k] =
            normalise(sums[find(stride * i + k)], get_corner_normal(i, k));
        this->sharp_features[i][1 + k] = groups.at(corners[i][k]).second;
      }
    }
  }  // end of MeshFacetTree::computeNodalNormals

  template <typename Facet>
  template <typename Point, typename Matrix>
  bool MeshFacetTree<Facet>::computeNormalDerivative(
      const std::vector<Facet>& facets,
      const Point& x,
      const Result& r,
      Matrix& h) const noexcept {
    using traits = MeshFacetTraits<Facet>;
    h = Matrix::zero();
    if ((r.facet < 0) || (!r.projection.interior)) {
      return false;
    }
    const auto& f = facets[r.facet];
    if ((!f.curved) && (this->nodal_normals.empty())) {
      return true;
    }
    const auto g = traits::computeGeometry(f, r.projection.coordinates);
    const auto& t = g.tangents;
    const auto& t2 = g.second_derivatives;
    // The closest point satisfies (x - y) . t_a = 0. Its derivation gives the
    // derivative of the reference coordinates with respect to x:
    //
    //   dc_a = m^{-1}_ab t_b . dx, with m_ab = t_a . t_b - (x - y) . t_ab
    //
    // whose matrix is positive definite, unless x is beyond a center of
    // curvature. The vectors m^{-1}_ab t_b are stored in `dc`, and the
    // contravariant vectors, i.e. the same ones for m_ab = t_a . t_b, in
    // `dual`.
    constexpr const auto eps = real{1e-10};
    const Point v = x - r.projection.point;
    auto dc = std::array<point_type, dimension - 1>{};
    auto dual = std::array<point_type, dimension - 1>{};
    if constexpr (dimension == 2) {
      const auto a = t[0] | t[0];
      const auto m = a - (v | t2[0]);
      if (!(m > eps * a)) {
        return false;
      }
      dual[0] = t[0] / a;
      dc[0] = t[0] / m;
    } else {
      const auto a = std::array<real, 3>{t[0] | t[0], t[0] | t[1], t[1] | t[1]};
      const auto m = std::array<real, 3>{a[0] - (v | t2[0]), a[1] - (v | t2[1]),
                                         a[2] - (v | t2[2])};
      const auto da = a[0] * a[2] - a[1] * a[1];
      const auto dm = m[0] * m[2] - m[1] * m[1];
      if (!((m[0] > eps * a[0]) && (dm > eps * da))) {
        return false;
      }
      dual[0] = (a[2] * t[0] - a[1] * t[1]) / da;
      dual[1] = (a[0] * t[1] - a[1] * t[0]) / da;
      dc[0] = (m[2] * t[0] - m[1] * t[1]) / dm;
      dc[1] = (m[0] * t[1] - m[1] * t[0]) / dm;
    }
    // derivatives of the normal with respect to the reference coordinates
    auto dn = std::array<point_type, dimension - 1>{};
    if (this->nodal_normals.empty()) {
      for (size_type a = 0; a != dimension - 1; ++a) {
        for (size_type b = 0; b != dimension - 1; ++b) {
          dn[a] -= (r.normal | t2[a + b]) * dual[b];
        }
      }
    } else {
      const auto s = traits::computeShapeFunctions(f, r.projection.coordinates);
      const auto& normals = this->nodal_normals[r.facet];
      auto n = point_type{};
      for (int i = 0; i != s.size; ++i) {
        n += s.values[i] * normals[i];
        for (size_type a = 0; a != dimension - 1; ++a) {
          dn[a] += s.gradients[i][a] * normals[i];
        }
      }
      for (auto& d : dn) {
        d = (d - (r.normal | d) * r.normal) / tfel::math::norm(n);
      }
    }
    for (size_type i = 0; i != dimension; ++i) {
      for (size_type j = 0; j != dimension; ++j) {
        for (size_type a = 0; a != dimension - 1; ++a) {
          h(i, j) += (dn[a][i] * dc[a][j] + dn[a][j] * dc[a][i]) / 2;
        }
      }
    }
    return true;
  }  // end of MeshFacetTree::computeNormalDerivative

  template <typename Facet>
  typename MeshFacetTree<Facet>::point_type
  MeshFacetTree<Facet>::computePseudoNormal(
      const std::vector<Facet>& facets,
      const int facet,
      const MeshFacetProjection<dimension>& p) const noexcept {
    using traits = MeshFacetTraits<Facet>;
    if (p.feature <= max_corners) {
      return this->pseudo_normals[facet][p.feature - 1];
    }
    auto r = point_type{};
    if constexpr (dimension == 3) {
      const auto& f = facets[facet];
      const auto k = p.feature - 1 - static_cast<int>(max_corners);
      auto e = this->neighbours[facet][k];
      if ((e.facet == facet) && (e.edge == k)) {
        return r;
      }
      const auto t = traits::getEdgeParameter(f, k, p.coordinates);
      const auto& p0 = traits::getCorner(f, k);
      const auto& p1 =
          traits::getCorner(f, (k + 1) % traits::getNumberOfCorners(f));
      r = traits::computeNormal(f, p.coordinates);
      for (; (e.facet != facet) || (e.edge != k);
           e = this->neighbours[e.facet][e.edge]) {
        const auto& g = facets[e.facet];
        const auto& q = traits::getCorner(g, e.edge);
        const auto same_direction = tfel::math::norm(point_type(q - p0)) <
                                    tfel::math::norm(point_type(q - p1));
        r += traits::computeNormal(
            g,
            traits::getEdgeCoordinates(g, e.edge, same_direction ? t : 1 - t));
      }
      if (const auto l = tfel::math::norm(r); l > 0) {
        r /= l;
      }
    }
    return r;
  }  // end of MeshFacetTree::computePseudoNormal

  template <typename Facet>
  bool MeshFacetTree<Facet>::isBehindBorder(const std::vector<Facet>& facets,
                                            const point_type& x,
                                            const Result& r) const noexcept {
    using traits = MeshFacetTraits<Facet>;
    // tolerance on the round-off errors, relative to the size of the facet
    constexpr const auto tolerance = real{1e-6};
    const auto& f = facets[r.facet];
    const auto& p = r.projection;
    const auto is_corner = p.feature <= static_cast<int>(max_corners);
    const point_type v = x - p.point;
    const point_type n =
        is_corner ? this->averaged_normals[r.facet][p.feature - 1]
                  : point_type(traits::computeNormal(f, p.coordinates));
    // component of v which is tangent to the facet, directed outside the
    // surface
    const point_type t = v - (v | n) * n;
    const auto l = tfel::math::norm(t);
    if (l <= tolerance * tfel::math::norm(point_type(f.upper - f.lower))) {
      return true;
    }
    auto turn = real{};
    for (int k = 0; k != traits::getNumberOfCorners(f); ++k) {
      if (f.curved) {
        const point_type m =
            traits::computeNormal(f, traits::getCornerCoordinates(f, k));
        const auto c = (m | t) / l;
        turn = std::max({turn, c, -c / 4});
      } else {
        // half of the angle with the next facets, unless this is a true edge
        // of the body. The factor covers the irregular meshes
        const auto& m = this->averaged_normals[r.facet][k];
        if ((m | n) > 0.85) {
          const auto c = 4 * (m | t) / l;
          // if the surface is concave, v may also be tilted along its border
          const auto concave =
              (point_type(m - n) |
               point_type(traits::getCorner(f, k) - p.point)) < 0;
          turn = std::max(turn, concave ? std::abs(c) : c);
        }
      }
    }
    return ((v | n) <= 0) && (l <= turn * std::abs(v | n));
  }  // end of MeshFacetTree::isBehindBorder

  template <typename Facet>
  template <typename Point>
  void MeshFacetTree<Facet>::orient(const std::vector<Facet>& facets,
                                    const Point& x,
                                    Result& best) const noexcept {
    using traits = MeshFacetTraits<Facet>;
    if (best.facet < 0) {
      return;
    }
    const auto& f = facets[best.facet];
    const auto& p = best.projection;
    // normal interpolated between the nodes of the facet, if the surface is
    // smoothed and if the closest point is not on an edge of the body
    const auto smooth = [this, &f, &p, &best]() noexcept {
      if (this->nodal_normals.empty() ||
          this->sharp_features[best.facet][p.feature]) {
        return;
      }
      const auto s = traits::computeShapeFunctions(f, p.coordinates);
      const auto& normals = this->nodal_normals[best.facet];
      auto m = Point{};
      for (int i = 0; i != s.size; ++i) {
        m += s.values[i] * normals[i];
      }
      best.normal = m / tfel::math::norm(m);
    };
    const auto d = std::sqrt(p.squared_distance);
    const Point v = x - p.point;
    const Point normal = traits::computeNormal(f, p.coordinates);
    if (p.feature == 0) {
      best.normal = normal;
      // `v` is normal to the facet. Its projection is used rather than its
      // norm: an error on the closest point is a displacement in the tangent
      // plane, which has no effect on the projection at the first order,
      // whereas the norm is the size of this error if the point is on the facet
      best.signed_distance = v | normal;
      smooth();
      return;
    }
    // size of the facet, to which the round-off errors are compared
    const auto size = tfel::math::norm(Point(f.upper - f.lower));
    Point n = this->computePseudoNormal(facets, best.facet, p);
    const auto is_border = !((n | n) > 0.0);
    if (is_border) {
      if (!this->isBehindBorder(facets, x, best)) {
        // the point is beside the surface
        best.normal = v / d;
        best.signed_distance = d;
        return;
      }
      n = normal;
    }
    best.signed_distance = ((v | n) >= 0.0) ? d : -d;
    // the normal is the gradient of the signed distance, which is not defined
    // on the corner or on the edge itself
    constexpr const auto corner_tolerance = real{1e-8};
    if (d > corner_tolerance * size) {
      best.normal = v / best.signed_distance;
    } else {
      best.normal = n;
    }
    smooth();
  }  // end of MeshFacetTree::orient

  template <typename Facet>
  size_type MeshFacetTree<Facet>::buildNode(const std::vector<Facet>& facets,
                                            const size_type first,
                                            const size_type last,
                                            const size_type leaf_size) {
    const auto node = static_cast<size_type>(this->nodes.size());
    this->nodes.push_back(Node{});
    // the bounding box of the subtree is the union of the bounding boxes of
    // its facets, computed bottom-up
    auto lower = point_type{};
    auto upper = point_type{};
    const auto mergeBounds = [&](const size_type k) {
      const auto& f = facets[this->order[k]];
      for (size_type d = 0; d != dimension; ++d) {
        lower[d] = (k == first) ? f.lower[d] : std::min(lower[d], f.lower[d]);
        upper[d] = (k == first) ? f.upper[d] : std::max(upper[d], f.upper[d]);
      }
    };
    if ((last - first) <= leaf_size) {
      // leaf: the bounding box is the union of the bounding boxes of the
      // facets of the range
      for (auto k = first; k != last; ++k) {
        mergeBounds(k);
      }
      this->nodes[node].first = first;
      this->nodes[node].last = last;
      this->nodes[node].lower = lower;
      this->nodes[node].upper = upper;
      return node;
    }
    // the splitting axis is the one of the largest spread of the centroids of
    // the facets of the range
    auto spread = std::array<real, 3>{};
    for (size_type d = 0; d != dimension; ++d) {
      auto lo = std::numeric_limits<real>::max();
      auto hi = std::numeric_limits<real>::lowest();
      for (size_type k = first; k != last; ++k) {
        const auto c = MeshFacetTraits<Facet>::centroid(facets[this->order[k]]);
        lo = std::min(lo, c[d]);
        hi = std::max(hi, c[d]);
      }
      spread[d] = hi - lo;
    }
    auto axis = 0;
    for (size_type d = 1; d != dimension; ++d) {
      if (spread[d] > spread[axis]) {
        axis = static_cast<int>(d);
      }
    }
    if (!(spread[axis] > 0.0)) {
      // the centroids of the range are identical: the range cannot be split,
      // it becomes a leaf
      for (auto k = first; k != last; ++k) {
        mergeBounds(k);
      }
      this->nodes[node].first = first;
      this->nodes[node].last = last;
      this->nodes[node].lower = lower;
      this->nodes[node].upper = upper;
      return node;
    }
    // the range is split at the median of the centroids along the axis. The
    // median facet belongs to the left subtree: nth_element guarantees that
    // the facets of [first, mid] are the ones whose centroid coordinate is
    // the smallest, hence the facets of the left subtree are the ones whose
    // centroid coordinate is smaller than or equal to the splitting
    // coordinate. The bounding boxes of the subtrees drive the pruning of the
    // search, hence the partition of the facets with equal centroids does not
    // affect the exactness of the query
    const auto mid = first + (last - first) / 2;
    std::nth_element(
        this->order.begin() + first, this->order.begin() + mid,
        this->order.begin() + last, [&facets, axis](const int a, const int b) {
          return MeshFacetTraits<Facet>::centroid(facets[a])[axis] <
                 MeshFacetTraits<Facet>::centroid(facets[b])[axis];
        });
    this->nodes[node].axis = axis;
    this->nodes[node].split =
        MeshFacetTraits<Facet>::centroid(facets[this->order[mid]])[axis];
    const auto left = this->buildNode(facets, first, mid + 1, leaf_size);
    const auto right = this->buildNode(facets, mid + 1, last, leaf_size);
    this->nodes[node].left = left;
    this->nodes[node].right = right;
    // the bounding box of the internal node is the union of the bounding
    // boxes of its children
    for (size_type d = 0; d != dimension; ++d) {
      lower[d] =
          std::min(this->nodes[left].lower[d], this->nodes[right].lower[d]);
      upper[d] =
          std::max(this->nodes[left].upper[d], this->nodes[right].upper[d]);
    }
    this->nodes[node].lower = lower;
    this->nodes[node].upper = upper;
    return node;
  }  // end of MeshFacetTree::buildNode

  template <typename Facet>
  template <typename Point>
  void MeshFacetTree<Facet>::search(const std::vector<Facet>& facets,
                                    const size_type node,
                                    const Point& x,
                                    Result& best) const noexcept {
    const auto& n = this->nodes[node];
    // the subtree is pruned when its bounding box is at least as far as the
    // best facet found so far: the bounding box of a subtree contains all the
    // facets of the subtree, hence the pruning is exact
    if (squaredBoxDistance(x, n.lower, n.upper, dimension) >=
        best.projection.squared_distance) {
      return;
    }
    if (n.left < 0) {
      // leaf: the facets of the range are evaluated exactly, the axis-aligned
      // bounding box of each facet pruning the evaluation
      for (auto k = n.first; k != n.last; ++k) {
        const auto& f = facets[this->order[k]];
        if (squaredBoxDistance(x, f.lower, f.upper, dimension) >=
            best.projection.squared_distance) {
          continue;
        }
        const auto p = MeshFacetTraits<Facet>::project(x, f);
        if (p.squared_distance < best.projection.squared_distance) {
          best.facet = this->order[k];
          best.projection = p;
        }
      }
      return;
    }
    // internal node: the child lying on the same side of the splitting plane
    // as the query point is visited first, so that a good estimate of the
    // distance is available early; the other child is pruned by its own
    // bounding box
    const auto near = (x[n.axis] < n.split) ? n.left : n.right;
    const auto far = (near == n.left) ? n.right : n.left;
    this->search(facets, near, x, best);
    this->search(facets, far, x, best);
  }  // end of MeshFacetTree::search

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_IXX */