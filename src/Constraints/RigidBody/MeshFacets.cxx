/*!
 * \file   src/Constraints/RigidBody/MeshFacets.cxx
 * \brief  implementation of the extraction of the boundary facets of a mesh
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <fstream>
#include <string>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx"

namespace mfem_mgis {

  void checkMeshFileAvailability(const std::string& file_name) {
    auto stream = std::ifstream(file_name.c_str());
    if (!stream.good()) {
      raise("the mesh file '" + file_name + "' cannot be read");
    }
  }  // end of checkMeshFileAvailability

  namespace {

    /*!
     * \brief check that a boundary element is selected by the attribute list
     * \param[in] attribute: attribute of the boundary element
     * \param[in] boundary_attributes: identifiers of the boundary elements to
     * extract; the whole boundary is selected if the list is empty
     * \return true if the boundary element must be extracted
     */
    bool isSelected(const int attribute,
                    const std::vector<size_type>& boundary_attributes) {
      return boundary_attributes.empty() ||
             (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                        attribute) != boundary_attributes.end());
    }

  }  // namespace

  std::vector<MeshFacet2D> extractMeshFacets2D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals) {
    if (mesh.SpaceDimension() != 2) {
      raise("extractMeshFacets2D: the spatial dimension of the mesh is " +
            std::to_string(mesh.SpaceDimension()) +
            ", whereas two is expected");
    }
    std::vector<MeshFacet2D> facets;
    auto vertices = mfem::Array<int>{};
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if (!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if (geometry != mfem::Geometry::SEGMENT) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is not a segment: the two-dimensional rigid bodies are built "
              "from segments");
      }
      mesh.GetBdrElementVertices(i, vertices);
      MeshFacet2D facet{};
      const auto* const v0 = mesh.GetVertex(vertices[0]);
      const auto* const v1 = mesh.GetVertex(vertices[1]);
      facet.p0 = makePoint<2>(v0[0], v0[1]);
      facet.p1 = makePoint<2>(v1[0], v1[1]);
      // normal of the segment: the boundary elements of a consistently
      // oriented mesh are oriented so that the direction from p0 to p1 leaves
      // the domain on the left, hence the outward normal reads (dy, -dx)
      const auto d = facet.p1 - facet.p0;
      auto n = makeVector<2>(d[1], -d[0]);
      const auto n_norm = norm(n);
      if (!(n_norm > 0.0)) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is degenerate");
      }
      n /= n_norm;
      if (reverse_normals) {
        n = -n;
      }
      facet.normal = n;
      for (size_type k = 0; k != 2; ++k) {
        facet.lower[k] = std::min(facet.p0[k], facet.p1[k]);
        facet.upper[k] = std::max(facet.p0[k], facet.p1[k]);
      }
      facets.push_back(facet);
    }
    if (facets.empty()) {
      raise(
          "extractMeshFacets2D: no boundary facet extracted: check the "
          "identifiers of the boundary elements");
    }
    return facets;
  }  // end of extractMeshFacets2D

  std::vector<MeshFacet3D> extractMeshFacets3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals) {
    if (mesh.SpaceDimension() != 3) {
      raise("extractMeshFacets3D: the spatial dimension of the mesh is " +
            std::to_string(mesh.SpaceDimension()) +
            ", whereas three is expected");
    }
    std::vector<MeshFacet3D> facets;
    auto vertices = mfem::Array<int>{};
    // a quadrilateral boundary element is split into the two triangles
    // (p0, p1, p2) and (p0, p2, p3), which keep the orientation of the element
    static constexpr std::array<std::array<int, 3>, 2> triangles{
        std::array<int, 3>{0, 1, 2}, std::array<int, 3>{0, 2, 3}};
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if (!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if ((geometry != mfem::Geometry::TRIANGLE) &&
          (geometry != mfem::Geometry::SQUARE)) {
        raise("extractMeshFacets3D: the boundary element " + std::to_string(i) +
              " is neither a triangle nor a quadrilateral: the "
              "three-dimensional rigid bodies are built from triangles and "
              "quadrilaterals");
      }
      mesh.GetBdrElementVertices(i, vertices);
      const auto ncorners = mfem::Geometry::NumVerts[geometry];
      // the corner nodes of the boundary element, in the order of the geometry
      auto corners = std::array<Point<3>, 4>{};
      for (int k = 0; k != ncorners; ++k) {
        const auto* const v = mesh.GetVertex(vertices[k]);
        corners[k] = makePoint<3>(v[0], v[1], v[2]);
      }
      const auto ntriangles = (geometry == mfem::Geometry::TRIANGLE) ? 1 : 2;
      for (int t = 0; t != ntriangles; ++t) {
        MeshFacet3D facet{};
        facet.p0 = corners[triangles[t][0]];
        facet.p1 = corners[triangles[t][1]];
        facet.p2 = corners[triangles[t][2]];
        // normal of the triangle: the right-hand rule over the corner nodes,
        // which points outward for a consistently oriented mesh
        const Point<3> e1 = facet.p1 - facet.p0;
        const Point<3> e2 = facet.p2 - facet.p0;
        auto n = cross_product(e1, e2);
        const auto n_norm = norm(n);
        if (!(n_norm > 0.0)) {
          raise("extractMeshFacets3D: the boundary element " +
                std::to_string(i) + " is degenerate");
        }
        n /= n_norm;
        if (reverse_normals) {
          n = -n;
        }
        facet.normal = n;
        for (size_type k = 0; k != 3; ++k) {
          const auto lo = std::min({facet.p0[k], facet.p1[k], facet.p2[k]});
          const auto hi = std::max({facet.p0[k], facet.p1[k], facet.p2[k]});
          facet.lower[k] = lo;
          facet.upper[k] = hi;
        }
        facets.push_back(facet);
      }
    }
    if (facets.empty()) {
      raise(
          "extractMeshFacets3D: no boundary facet extracted: check the "
          "identifiers of the boundary elements");
    }
    return facets;
  }  // end of extractMeshFacets3D

}  // end of namespace mfem_mgis