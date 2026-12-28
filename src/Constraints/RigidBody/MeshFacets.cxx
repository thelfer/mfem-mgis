/*!
 * \file   src/Constraints/RigidBody/MeshFacets.cxx
 * \brief  implementation of the extraction of the boundary facets of a mesh
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <string>
#include <vector>
#include "mfem/mesh/mesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/pmesh.hpp"
#endif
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

    /*!
     * \brief check that the facets can be extracted from the mesh
     * \param[in] f: name of the calling function
     * \param[in] mesh: finite element mesh
     * \param[in] boundary_attributes: identifiers of the boundary elements
     */
    void checkMesh(const std::string& f,
                   const mfem::Mesh& mesh,
                   const std::vector<size_type>& boundary_attributes) {
#ifdef MFEM_USE_MPI
      if (dynamic_cast<const mfem::ParMesh*>(&mesh) != nullptr) {
        raise(f +
              ": the mesh is a parallel mesh, each process would only see its "
              "own part of the surface of the body. A sequential mesh is "
              "required");
      }
#endif
      for (const auto a : boundary_attributes) {
        auto found = false;
        for (int i = 0; (i != mesh.GetNBE()) && (!found); ++i) {
          found = mesh.GetBdrAttribute(i) == a;
        }
        if (!found) {
          raise(f + ": no boundary element has the identifier " +
                std::to_string(a));
        }
      }
    }  // end of checkMesh

    /*!
     * \brief corners of the boundary elements
     *
     * If the mesh has nodes (curved or moved mesh), they define the geometry and
     * the vertices are not up to date: `mfem::Mesh::MoveNodes` and
     * `mfem::Mesh::Transform` only modify the nodes.
     */
    struct CornersExtractor {
      CornersExtractor(const mfem::Mesh& m) : mesh(m) {}
      /*!
       * \brief corners of a boundary element
       * \param[in] i: index of the boundary element
       */
      std::array<std::array<real, 3>, 4> operator()(const int i) {
        const auto dim = this->mesh.SpaceDimension();
        auto r = std::array<std::array<real, 3>, 4>{};
        this->mesh.GetBdrElementVertices(i, this->vertices);
        if (this->mesh.GetNodes() == nullptr) {
          for (int k = 0; k != this->vertices.Size(); ++k) {
            const auto* const v = this->mesh.GetVertex(this->vertices[k]);
            std::copy(v, v + dim, r[k].begin());
          }
          return r;
        }
        this->mesh.GetBdrElementTransformation(i, &(this->transformation));
        const auto& rule = *(mfem::Geometries.GetVertices(
            this->mesh.GetBdrElementGeometry(i)));
        this->transformation.Transform(rule, this->points);
        for (int k = 0; k != this->vertices.Size(); ++k) {
          for (int d = 0; d != dim; ++d) {
            r[k][d] = this->points(d, k);
          }
        }
        // two elements sharing a vertex may give slightly different positions:
        // the first one is used by both, so that the facets are exactly joined.
        // The positions truly differ on a periodic mesh.
        const auto distance = [dim](const auto& a, const auto& b) {
          auto d2 = real{};
          for (int d = 0; d != dim; ++d) {
            d2 += (a[d] - b[d]) * (a[d] - b[d]);
          }
          return std::sqrt(d2);
        };
        const auto size = distance(r[0], r[1]);
        for (int k = 0; k != this->vertices.Size(); ++k) {
          const auto& p =
              this->positions.try_emplace(this->vertices[k], r[k]).first->second;
          if (distance(p, r[k]) < 1e-8 * size) {
            r[k] = p;
          }
        }
        return r;
      }

     private:
      const mfem::Mesh& mesh;
      mfem::Array<int> vertices;
      mfem::IsoparametricTransformation transformation;
      mfem::DenseMatrix points;
      std::map<int, std::array<real, 3>> positions;
    };

    /*!
     * \brief states if a boundary element is ignored because it lies inside the
     * mesh, such as the interface between two materials. It is only extracted if
     * its identifier is explicitly given
     */
    bool isIgnored(const mfem::Mesh& mesh,
                   const int i,
                   const std::vector<size_type>& boundary_attributes) {
      return boundary_attributes.empty() &&
             mesh.FaceIsInterior(mesh.GetBdrElementFaceIndex(i));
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
    checkMesh("extractMeshFacets2D", mesh, boundary_attributes);
    std::vector<MeshFacet2D> facets;
    auto get_corners = CornersExtractor{mesh};
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if ((!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) ||
          (isIgnored(mesh, i, boundary_attributes))) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if (geometry != mfem::Geometry::SEGMENT) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is not a segment: the two-dimensional rigid bodies are built "
              "from segments");
      }
      MeshFacet2D facet{};
      const auto nodes = get_corners(i);
      const auto& v0 = nodes[0];
      const auto& v1 = nodes[1];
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
    checkMesh("extractMeshFacets3D", mesh, boundary_attributes);
    std::vector<MeshFacet3D> facets;
    auto get_corners = CornersExtractor{mesh};
    // a quadrilateral boundary element is split into the two triangles
    // (p0, p1, p2) and (p0, p2, p3), which keep the orientation of the element
    static constexpr std::array<std::array<int, 3>, 2> triangles{
        std::array<int, 3>{0, 1, 2}, std::array<int, 3>{0, 2, 3}};
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if ((!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) ||
          (isIgnored(mesh, i, boundary_attributes))) {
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
      const auto nodes = get_corners(i);
      const auto ncorners = mfem::Geometry::NumVerts[geometry];
      // the corner nodes of the boundary element, in the order of the geometry
      auto corners = std::array<Point<3>, 4>{};
      for (int k = 0; k != ncorners; ++k) {
        const auto& v = nodes[k];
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