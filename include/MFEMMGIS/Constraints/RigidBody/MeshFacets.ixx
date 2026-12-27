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
#include <numeric>
#include <utility>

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
                                   const size_type leaf_size) {
    this->order.resize(facets.size());
    std::iota(this->order.begin(), this->order.end(), 0);
    this->nodes.clear();
    if (!facets.empty()) {
      std::ignore = this->buildNode(facets, 0, facets.size(), leaf_size);
    }
  }  // end of MeshFacetTree::build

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
        const auto e2 = MeshFacetTraits<Facet>::closestPoint(x, f, y, interior);
        if (e2 < best.squared_distance) {
          best.facet = this->order[k];
          best.interior = interior;
          best.squared_distance = e2;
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