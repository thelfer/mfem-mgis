/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/MeshFacets.ixx
 * \brief  This file implements the methods of the `MeshFacetTree` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_IXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_IXX

#include <algorithm>
#include <array>
#include <cmath>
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
    this->computePseudoNormals(facets);
    this->corner_normals.clear();
    this->sharp_features.clear();
    if (smoothing_angle > 0) {
      this->computeCornerNormals(facets, smoothing_angle);
    }
  }  // end of MeshFacetTree::build

  template <typename Facet>
  void MeshFacetTree<Facet>::computeCornerNormals(
      const std::vector<Facet>& facets, const real smoothing_angle) {
    using traits = MeshFacetTraits<Facet>;
    using point_type = typename traits::point_type;
    constexpr const size_type dimension = traits::dimension;
    const auto c = std::cos(smoothing_angle);
    const auto get_corners = [](const Facet& f) {
      if constexpr (dimension == 2) {
        return std::array<point_type, 2>{f.p0, f.p1};
      } else {
        return std::array<point_type, 3>{f.p0, f.p1, f.p2};
      }
    };
    const auto key = [](const point_type& p) {
      auto k = std::array<real, dimension>{};
      for (size_type d = 0; d != dimension; ++d) {
        k[d] = p[d];
      }
      return k;
    };
    // the corners of the facets are gathered by a union-find: the corner j of the
    // facet i has the index (dimension * i + j), and two of them are joined if
    // their facets are neighbours and if their common edge (3D) or their common
    // corner (2D) is smooth
    auto parents = std::vector<std::size_t>(dimension * facets.size());
    std::iota(parents.begin(), parents.end(), std::size_t{});
    const auto find = [&parents](std::size_t i) {
      while (parents[i] != i) {
        parents[i] = parents[parents[i]];
        i = parents[i];
      }
      return i;
    };
    const auto is_smooth = [&facets, c](const std::size_t i,
                                        const std::size_t k) {
      return (facets[i].normal | facets[k].normal) >= c;
    };
    using key_type = std::array<real, dimension>;
    this->corner_normals.resize(facets.size());
    this->sharp_features.assign(facets.size(), {});
    auto corners = std::map<key_type, std::vector<std::size_t>>{};
    for (std::size_t i = 0; i != facets.size(); ++i) {
      const auto p = get_corners(facets[i]);
      for (size_type j = 0; j != dimension; ++j) {
        corners[key(p[j])].push_back(dimension * i + j);
      }
    }
    if constexpr (dimension == 2) {
      for (const auto& [k, l] : corners) {
        if ((l.size() == 2) && is_smooth(l[0] / 2, l[1] / 2)) {
          parents[find(l[0])] = find(l[1]);
        }
      }
    } else {
      // corners of the edges, in the order of the features
      constexpr auto edges = std::array<std::array<int, 2>, 3>{
          std::array<int, 2>{0, 1}, {0, 2}, {1, 2}};
      // the indices of the first corner of the edge, then of the second one
      using side_type = std::array<std::size_t, 3>;
      auto sides = std::map<std::pair<key_type, key_type>,
                            std::vector<side_type>>{};
      for (std::size_t i = 0; i != facets.size(); ++i) {
        const auto p = get_corners(facets[i]);
        for (std::size_t e = 0; e != 3; ++e) {
          auto k0 = std::pair{key(p[edges[e][0]]), 3 * i + edges[e][0]};
          auto k1 = std::pair{key(p[edges[e][1]]), 3 * i + edges[e][1]};
          if (k1.first < k0.first) {
            std::swap(k0, k1);
          }
          sides[{k0.first, k1.first}].push_back({k0.second, k1.second, e});
        }
      }
      for (const auto& [k, l] : sides) {
        if (l.size() < 2) {
          continue;
        }
        if ((l.size() == 2) && is_smooth(l[0][0] / 3, l[1][0] / 3)) {
          parents[find(l[0][0])] = find(l[1][0]);
          parents[find(l[0][1])] = find(l[1][1]);
          continue;
        }
        for (const auto& side : l) {
          this->sharp_features[side[0] / 3][4 + side[2]] = true;
        }
      }
    }
    auto sums = std::vector<point_type>(parents.size(), point_type{});
    for (std::size_t i = 0; i != facets.size(); ++i) {
      const auto p = get_corners(facets[i]);
      for (size_type j = 0; j != dimension; ++j) {
        auto w = real{1};
        if constexpr (dimension == 3) {
          const point_type a = p[(j + 1) % 3] - p[j];
          const point_type b = p[(j + 2) % 3] - p[j];
          w = std::atan2(tfel::math::norm(cross_product(a, b)), a | b);
        }
        sums[find(dimension * i + j)] += w * facets[i].normal;
      }
    }
    for (const auto& [k, l] : corners) {
      const auto sharp = std::any_of(l.begin(), l.end(), [&](const auto i) {
        return find(i) != find(l.front());
      });
      for (const auto i : l) {
        const auto& m = sums[find(i)];
        const auto m_norm = tfel::math::norm(m);
        this->corner_normals[i / dimension][i % dimension] =
            m_norm > 0 ? point_type(m / m_norm) : facets[i / dimension].normal;
        this->sharp_features[i / dimension][1 + (i % dimension)] = sharp;
      }
    }
  }  // end of MeshFacetTree::computeCornerNormals

  template <typename Facet>
  template <typename Matrix>
  void MeshFacetTree<Facet>::computeNormalDerivative(
      const std::vector<Facet>& facets,
      const Result& r,
      Matrix& h) const noexcept {
    constexpr const size_type dimension = MeshFacetTraits<Facet>::dimension;
    h = Matrix::zero();
    if (this->corner_normals.empty() || (r.facet < 0)) {
      return;
    }
    const auto& f = facets[r.facet];
    const auto& normals = this->corner_normals[r.facet];
    const auto gradients = MeshFacetTraits<Facet>::gradients(f);
    // m is the interpolated normal before its normalisation, n = m / |m|, hence
    // dn = (I - n x n) dm / |m|
    auto m = typename MeshFacetTraits<Facet>::point_type{};
    auto dm = Matrix::zero();
    for (size_type i = 0; i != dimension; ++i) {
      const auto w = (i == 0 ? real{1} : real{}) +
                     (gradients[i] | (r.closest_point - f.p0));
      m += w * normals[i];
      for (size_type a = 0; a != dimension; ++a) {
        for (size_type b = 0; b != dimension; ++b) {
          dm(a, b) += normals[i][a] * gradients[i][b];
        }
      }
    }
    const auto m_norm = tfel::math::norm(m);
    auto dn = Matrix::zero();
    for (size_type a = 0; a != dimension; ++a) {
      for (size_type b = 0; b != dimension; ++b) {
        for (size_type k = 0; k != dimension; ++k) {
          dn(a, b) += ((a == k ? real{1} : real{}) - r.normal[a] * r.normal[k]) *
                      dm(k, b) / m_norm;
        }
      }
    }
    for (size_type a = 0; a != dimension; ++a) {
      for (size_type b = 0; b != dimension; ++b) {
        h(a, b) = (dn(a, b) + dn(b, a)) / 2;
      }
    }
  }  // end of MeshFacetTree::computeNormalDerivative

  template <typename Facet>
  void MeshFacetTree<Facet>::computePseudoNormals(
      const std::vector<Facet>& facets) {
    using traits = MeshFacetTraits<Facet>;
    using point_type = typename traits::point_type;
    constexpr const size_type dimension = traits::dimension;
    using Key = std::array<real, 2 * dimension>;
    // the corners of two neighbouring facets have the same coordinates
    const auto key = [](const point_type& a, const point_type& b) {
      auto k = Key{};
      for (size_type d = 0; d != dimension; ++d) {
        k[d] = a[d];
        k[dimension + d] = b[d];
      }
      return k;
    };
    struct Feature {
      point_type normal{};
      // number of facets, and sum of their orientations, which vanishes if two
      // facets of same orientation share the feature
      int facets = 0;
      int orientation = 0;
      bool border = false;
    };
    auto corners = std::map<Key, Feature>{};
    auto edges = std::map<Key, Feature>{};
    const auto is_border = [](const Feature& f) { return f.facets == 1; };
    const auto check = [](const Feature& f) {
      if ((f.facets == 2) && (f.orientation != 0)) {
        raise(
            "MeshFacetTree::build: two neighbouring facets of the surface of "
            "the rigid body do not have the same orientation");
      }
    };
    this->pseudo_normals.assign(facets.size(), {});
    this->averaged_normals.assign(facets.size(), {});
    if constexpr (dimension == 2) {
      for (const auto& f : facets) {
        const point_type d = f.p1 - f.p0;
        const auto side = f.normal[0] * d[1] - f.normal[1] * d[0] > 0 ? 1 : -1;
        for (const auto& [p, o] : {std::pair{f.p0, -side}, {f.p1, side}}) {
          auto& c = corners[key(p, p)];
          c.normal += f.normal;
          ++c.facets;
          c.orientation += o;
        }
      }
      for (const auto& [k, c] : corners) {
        check(c);
      }
      for (std::size_t i = 0; i != facets.size(); ++i) {
        const auto& f = facets[i];
        auto& n = this->pseudo_normals[i];
        n[0] = f.normal;
        for (const auto& [j, p] : {std::pair{1, f.p0}, {2, f.p1}}) {
          const auto& c = corners.at(key(p, p));
          n[j] = is_border(c) ? point_type{} : c.normal;
          this->averaged_normals[i][j - 1] = c.normal;
        }
      }
    } else {
      const auto edge_key = [&key](const point_type& a, const point_type& b) {
        const auto k = key(a, b);
        const auto r = key(b, a);
        return (k < r) ? std::pair{k, 1} : std::pair{r, -1};
      };
      for (const auto& f : facets) {
        const auto p = std::array<point_type, 3>{f.p0, f.p1, f.p2};
        const point_type e1 = f.p1 - f.p0;
        const point_type e2 = f.p2 - f.p0;
        const auto side = (cross_product(e1, e2) | f.normal) > 0 ? 1 : -1;
        for (int i = 0; i != 3; ++i) {
          const point_type a = p[(i + 1) % 3] - p[i];
          const point_type b = p[(i + 2) % 3] - p[i];
          const auto angle =
              std::atan2(tfel::math::norm(cross_product(a, b)), a | b);
          auto& c = corners[key(p[i], p[i])];
          c.normal += angle * f.normal;
          ++c.facets;
          const auto [k, o] = edge_key(p[i], p[(i + 1) % 3]);
          auto& e = edges[k];
          e.normal += f.normal;
          ++e.facets;
          e.orientation += o * side;
        }
      }
      for (const auto& [k, e] : edges) {
        check(e);
        if (is_border(e)) {
          // the corners of a free edge belong to the border of the surface
          auto a = point_type{};
          auto b = point_type{};
          for (size_type d = 0; d != dimension; ++d) {
            a[d] = k[d];
            b[d] = k[dimension + d];
          }
          corners.at(key(a, a)).border = true;
          corners.at(key(b, b)).border = true;
        }
      }
      for (std::size_t i = 0; i != facets.size(); ++i) {
        const auto& f = facets[i];
        auto& n = this->pseudo_normals[i];
        n[0] = f.normal;
        for (const auto& [j, p] :
             {std::pair{1, f.p0}, {2, f.p1}, {3, f.p2}}) {
          const auto& c = corners.at(key(p, p));
          n[j] = c.border ? point_type{} : c.normal;
          this->averaged_normals[i][j - 1] = c.normal;
        }
        for (const auto& [j, a, b] :
             {std::tuple{4, f.p0, f.p1}, {5, f.p0, f.p2}, {6, f.p1, f.p2}}) {
          const auto& e = edges.at(edge_key(a, b).first);
          n[j] = is_border(e) ? point_type{} : e.normal;
        }
      }
    }
    const auto normalise = [](auto& values) {
      for (auto& normals : values) {
        for (auto& n : normals) {
          if (const auto l = tfel::math::norm(n); l > 0.0) {
            n /= l;
          }
        }
      }
    };
    normalise(this->pseudo_normals);
    normalise(this->averaged_normals);
  }  // end of MeshFacetTree::computePseudoNormals

  template <typename Facet>
  template <typename Point>
  bool MeshFacetTree<Facet>::isBehindBorder(const std::vector<Facet>& facets,
                                            const Point& x,
                                            const Result& r) const noexcept {
    constexpr const auto dimension =
        static_cast<int>(MeshFacetTraits<Facet>::dimension);
    // tolerance on the round-off errors, relative to the size of the facet
    constexpr const auto tolerance = real{1e-6};
    const auto& f = facets[r.facet];
    const auto& normals = this->averaged_normals[r.facet];
    const auto is_corner = (r.feature >= 1) && (r.feature <= dimension);
    const Point v = x - r.closest_point;
    const Point n = is_corner ? normals[r.feature - 1] : f.normal;
    // component of v which is tangent to the surface, directed outside it
    const Point t = v - (v | n) * n;
    const auto l = tfel::math::norm(t);
    if (l <= tolerance * tfel::math::norm(Point(f.upper - f.lower))) {
      return true;
    }
    const auto corners = [&f] {
      if constexpr (dimension == 2) {
        return std::array<Point, 2>{f.p0, f.p1};
      } else {
        return std::array<Point, 3>{f.p0, f.p1, f.p2};
      }
    }();
    auto turn = real{};
    for (int k = 0; k != dimension; ++k) {
      // half of the angle with the next facets, unless this is a true edge of
      // the body. The factor covers the irregular meshes
      const auto& m = normals[k];
      if ((m | n) > 0.85) {
        const auto c = 4 * (m | t) / l;
        // if the surface is concave, v may also be tilted along its border
        const auto concave =
            (Point(m - n) | Point(corners[k] - r.closest_point)) < 0;
        turn = std::max(turn, concave ? std::abs(c) : c);
      }
    }
    return ((v | n) <= 0) && (l <= turn * std::abs(v | n));
  }  // end of MeshFacetTree::isBehindBorder

  template <typename Facet>
  template <typename Point>
  void MeshFacetTree<Facet>::orient(const std::vector<Facet>& facets,
                                    const Point& x,
                                    Result& best) const noexcept {
    if (best.facet < 0) {
      return;
    }
    // normal interpolated between the corners of the facet, if the surface is
    // smoothed and if the closest point is not on an edge of the body
    const auto smooth = [this, &facets, &best]() noexcept {
      if (this->corner_normals.empty() ||
          this->sharp_features[best.facet][best.feature]) {
        return;
      }
      const auto& f = facets[best.facet];
      const auto& normals = this->corner_normals[best.facet];
      const auto gradients = MeshFacetTraits<Facet>::gradients(f);
      auto m = Point{};
      for (size_type i = 0; i != MeshFacetTraits<Facet>::dimension; ++i) {
        const auto w = (i == 0 ? real{1} : real{}) +
                       (gradients[i] | (best.closest_point - f.p0));
        m += w * normals[i];
      }
      best.normal = m / tfel::math::norm(m);
    };
    const auto d = std::sqrt(best.squared_distance);
    const auto& f = facets[best.facet];
    const Point v = x - best.closest_point;
    if (best.feature == 0) {
      best.normal = f.normal;
      best.signed_distance = ((v | f.normal) >= 0.0) ? d : -d;
      smooth();
      return;
    }
    // size of the facet, to which the round-off errors are compared
    const auto size = tfel::math::norm(Point(f.upper - f.lower));
    Point n = this->pseudo_normals[best.facet][best.feature];
    const auto is_border = !((n | n) > 0.0);
    if (is_border) {
      if (!this->isBehindBorder(facets, x, best)) {
        // the point is beside the surface
        best.normal = v / d;
        best.signed_distance = d;
        return;
      }
      n = f.normal;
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
    using point_type = typename MeshFacetTraits<Facet>::point_type;
    constexpr const size_type dimension = MeshFacetTraits<Facet>::dimension;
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
    constexpr const size_type dimension = MeshFacetTraits<Facet>::dimension;
    const auto& n = this->nodes[node];
    // the subtree is pruned when its bounding box is at least as far as the
    // best facet found so far: the bounding box of a subtree contains all the
    // facets of the subtree, hence the pruning is exact
    if (squaredBoxDistance(x, n.lower, n.upper, dimension) >=
        best.squared_distance) {
      return;
    }
    if (n.left < 0) {
      // leaf: the facets of the range are evaluated exactly, the axis-aligned
      // bounding box of each facet pruning the evaluation
      for (auto k = n.first; k != n.last; ++k) {
        const auto& f = facets[this->order[k]];
        if (squaredBoxDistance(x, f.lower, f.upper, dimension) >=
            best.squared_distance) {
          continue;
        }
        auto y = typename MeshFacetTraits<Facet>::point_type{};
        auto interior = false;
        auto feature = int{};
        const auto e2 =
            MeshFacetTraits<Facet>::closestPoint(x, f, y, interior, feature);
        if (e2 < best.squared_distance) {
          best.facet = this->order[k];
          best.interior = interior;
          best.squared_distance = e2;
          best.closest_point = y;
          best.feature = feature;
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