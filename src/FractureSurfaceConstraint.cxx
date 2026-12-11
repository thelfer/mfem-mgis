/*!
 * \file   src/FractureSurfaceConstraint.cxx
 * \brief  This file implements the `FractureSurfaceConstraint` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/fe.hpp>
#include <mfem/fem/eltrans.hpp>
#include <mfem/fem/intrules.hpp>
#include <mfem/linalg/constraints.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/FractureSurfaceConstraint.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief tolerance on the gap `n_i . u_i` used to decide whether a node
     * of the fracture surface belongs to the active set
     * \note a node is added to the active set as soon as its gap is greater
     * than or equal to `-gap_tolerance`, so that nodes at contact (gap equal
     * to zero) as well as slightly interpenetrating nodes are constrained by
     * the equality `n_i . u_i = 0`
     */
    constexpr const auto gap_tolerance = real{1e-10};

    template <bool parallel>
    void checkBoundaryAttributes(const FiniteElementDiscretization& fed,
                                 const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(atts.size(), 0);
      for (size_type i = 0; i != atts.size(); ++i) {
        for (int b = 0; b != mesh.GetNBE(); ++b) {
          if (mesh.GetBdrAttribute(b) == static_cast<int>(atts[i])) {
            local_found[i] = 1;
            break;
          }
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // in parallel computations, the mesh is partitioned, hence an
        // attribute may be absent from a given process while being present
        // elsewhere. The check is therefore done globally
        auto& fespace = fed.getFiniteElementSpace<parallel>();
        const auto comm = fespace.GetComm();
        auto global_found = std::vector<int>(atts.size(), 0);
        MPI_Allreduce(local_found.data(), global_found.data(),
                      local_found.size(), MPI_INT, MPI_MAX, comm);
        local_found = std::move(global_found);
      }
#endif /* MFEM_USE_MPI */
      for (size_type i = 0; i != atts.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "FractureSurfaceConstraint::"
              "FractureSurfaceConstraint: boundary "
              "attribute " +
              std::to_string(atts[i]) + " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

    /*!
     * \brief check that the vector dimension of the finite element space is
     * equal to the spatial dimension of the mesh
     * \param[in] fed: finite element discretization
     * \throws std::runtime_error if the vector dimension differs from the
     * spatial dimension of the mesh
     * \note the normal displacement constraints rely on
     * mfem::BuildNormalConstraints, which computes the normals with
     * mfem::CalcOrtho; the latter requires the number of components of the
     * unknowns, i.e. the vector dimension of the finite element space, to be
     * equal to the spatial dimension of the mesh
     */
    template <bool parallel>
    void checkNormalDisplacementDimensions(
        const FiniteElementDiscretization& fed) {
      const auto vdim = fed.getFiniteElementSpace<parallel>().GetVDim();
      const auto dimension = fed.getMesh<parallel>().Dimension();
      if (vdim != dimension) {
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: the vector dimension "
            "of the finite element space (" +
            std::to_string(vdim) +
            ") must be equal to the spatial "
            "dimension of the mesh (" +
            std::to_string(dimension) + ")");
      }
    }  // end of checkNormalDisplacementDimensions

    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraintsDispatch(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        mfem::Array<int>& row_starts) {
      if (atts.empty()) {
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: at least one "
            "boundary attribute is required");
      }
      auto constrained_atts = mfem::Array<int>{};
      for (const auto att : atts) {
        constrained_atts.Append(static_cast<int>(att));
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkNormalDisplacementDimensions<true>(fed);
        checkBoundaryAttributes<true>(fed, atts);
        // NOTE: `mfem::ParBuildNormalConstraints` does not modify the finite
        // element space, it only reads the mesh and the dof numbering, hence
        // the const_cast
        auto& pfespace = const_cast<mfem::ParFiniteElementSpace&>(
            fed.getFiniteElementSpace<true>());
        return std::unique_ptr<mfem::SparseMatrix>{
            mfem::ParBuildNormalConstraints(pfespace, constrained_atts,
                                            row_starts)};
#else  /* MFEM_USE_MPI */
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkNormalDisplacementDimensions<false>(fed);
      checkBoundaryAttributes<false>(fed, atts);
      // NOTE: `mfem::BuildNormalConstraints` does not modify the finite
      // element space, it only reads the mesh and the dof numbering, hence
      // the const_cast
      auto& fespace = const_cast<mfem::FiniteElementSpace&>(
          fed.getFiniteElementSpace<false>());
      return std::unique_ptr<mfem::SparseMatrix>{mfem::BuildNormalConstraints(
          fespace, constrained_atts, row_starts, false)};
    }  // end of buildNormalConstraintsDispatch

    /*!
     * \brief extract the identifiers of the constrained boundaries from the
     * parameters of the constraint
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint
     * \return the identifiers of the constrained boundaries
     * \throws std::runtime_error if no boundary is selected or if the
     * parameters are invalid
     */
    std::vector<size_type> getBoundaryIdentifiers(
        attributes::Throwing may_throw,
        const FiniteElementDiscretization& fed,
        const Parameters& params) {
      checkParameters(may_throw, params,
                      std::vector<std::string>{"Boundary", "Boundaries",
                                               "Strategy"});
      if (contains(params, "Boundary") && contains(params, "Boundaries")) {
        raise(
            "FractureSurfaceConstraint: both Boundary and "
            "Boundaries parameters specified");
      }
      if (!contains(params, "Boundary") && !contains(params, "Boundaries")) {
        raise(
            "FractureSurfaceConstraint: no parameter named "
            "Boundary nor Boundaries given");
      }
      const auto& p = contains(params, "Boundary")
                          ? get(may_throw, params, "Boundary")
                          : get(may_throw, params, "Boundaries");
      return getBoundariesIdentifiers(may_throw, fed, p);
    }  // end of getBoundaryIdentifiers

    /*!
     * \brief check that the constrained boundaries are true boundaries whose
     * normals are oriented outward
     *
     * The inequality `n . u <= gap` presumes that the normals are oriented
     * outward, which presupposes that the constrained boundary is a
     * true boundary, i.e. that each constrained boundary element belongs to
     * a unique volume element. This function checks that:
     * - each constrained boundary element belongs to a unique volume element,
     *   by matching the corner vertices of the boundary elements with the
     *   faces/edges of the volume elements;
     * - the normal of each constrained boundary element, computed as in
     *   mfem::BuildNormalConstraints at the parametric center of the element,
     *   points away from the interior of the associated volume element. The
     *   interior of the volume element is approximated by the average of its
     *   corner vertices, which is valid for convex elements.
     * \param[in] fed: finite element discretization
     * \param[in] atts: identifiers of the constrained boundaries
     * \return an empty string if the check passes, else the error message
     */
    template <bool parallel>
    std::string checkTrueOutwardBoundaries(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      const auto dim = mesh.Dimension();

      // constrained boundary elements
      std::vector<int> constrained_bdr;
      for (int i = 0; i != mesh.GetNBE(); ++i) {
        const int att = mesh.GetBdrAttribute(i);
        if (std::find(atts.begin(), atts.end(), att) != atts.end()) {
          constrained_bdr.push_back(i);
        }
      }

      // map from the sorted corner vertices of the constrained boundary
      // elements to the boundary element indices
      std::map<std::vector<int>, int> corner_map;
      for (const int i : constrained_bdr) {
        auto vertices = mfem::Array<int>{};
        mesh.GetBdrElementVertices(i, vertices);
        const auto gt = mesh.GetBdrElementGeometry(i);
        const auto ncorners = mfem::Geometry::NumVerts[gt];
        std::vector<int> corners(vertices.begin(), vertices.begin() + ncorners);
        std::sort(corners.begin(), corners.end());
        corner_map[corners] = i;
      }

      // enumerate the faces/edges of the volume elements and associate the
      // constrained boundary elements with the volume elements they belong
      // to
      std::vector<int> nb_volume_elements(mesh.GetNBE(), 0);
      std::vector<int> volume_element(mesh.GetNBE(), -1);
      auto evertices = mfem::Array<int>{};
      for (int e = 0; e != mesh.GetNE(); ++e) {
        const auto gt = mesh.GetElementGeometry(e);
        mesh.GetElementVertices(e, evertices);
        const auto associate = [&](const int* local_vertices, const int nvert) {
          std::vector<int> corners(nvert);
          for (int k = 0; k != nvert; ++k) {
            corners[k] = evertices[local_vertices[k]];
          }
          std::sort(corners.begin(), corners.end());
          const auto it = corner_map.find(corners);
          if (it != corner_map.end()) {
            ++nb_volume_elements[it->second];
            volume_element[it->second] = e;
          }
        };
        switch (gt) {
          case mfem::Geometry::SQUARE: {
            for (int f = 0; f != 4; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::SQUARE>::Edges[f],
                  2);
            }
            break;
          }
          case mfem::Geometry::TRIANGLE: {
            for (int f = 0; f != 3; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::TRIANGLE>::Edges[f],
                  2);
            }
            break;
          }
          case mfem::Geometry::CUBE: {
            for (int f = 0; f != 6; ++f) {
              associate(
                  mfem::Geometry::Constants<mfem::Geometry::CUBE>::FaceVert[f],
                  4);
            }
            break;
          }
          case mfem::Geometry::TETRAHEDRON: {
            for (int f = 0; f != 4; ++f) {
              associate(mfem::Geometry::Constants<
                            mfem::Geometry::TETRAHEDRON>::FaceVert[f],
                        3);
            }
            break;
          }
          case mfem::Geometry::PRISM: {
            using constants = mfem::Geometry::Constants<mfem::Geometry::PRISM>;
            for (int f = 0; f != constants::NumFaces; ++f) {
              associate(constants::FaceVert[f],
                        mfem::Geometry::NumVerts[constants::FaceTypes[f]]);
            }
            break;
          }
          case mfem::Geometry::PYRAMID: {
            using constants =
                mfem::Geometry::Constants<mfem::Geometry::PYRAMID>;
            for (int f = 0; f != constants::NumFaces; ++f) {
              associate(constants::FaceVert[f],
                        mfem::Geometry::NumVerts[constants::FaceTypes[f]]);
            }
            break;
          }
          default:
            return "FractureSurfaceConstraint: the boundary check "
                   "does not support " +
                   std::string{mfem::Geometry::Name[gt]} + " volume elements";
        }
      }

      // checking each constrained boundary element
      for (const int i : constrained_bdr) {
        const auto att = mesh.GetBdrAttribute(i);
        if (nb_volume_elements[i] == 0) {
          return "FractureSurfaceConstraint: boundary element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") does not belong to any volume element";
        }
        if (nb_volume_elements[i] > 1) {
          return "FractureSurfaceConstraint: boundary element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") belongs to " + std::to_string(nb_volume_elements[i]) +
                 " volume elements, hence it is not a true boundary";
        }
        // checking the orientation of the normal
        const int e = volume_element[i];
        // average of the corner vertices of the boundary and volume elements,
        // approximating their centroids
        mfem::Vector p_b(dim), p_e(dim);
        p_b = 0.0;
        p_e = 0.0;
        {
          auto bdr_vertices = mfem::Array<int>{};
          mesh.GetBdrElementVertices(i, bdr_vertices);
          const auto ncorners =
              mfem::Geometry::NumVerts[mesh.GetBdrElementGeometry(i)];
          for (int k = 0; k != ncorners; ++k) {
            const auto* v = mesh.GetVertex(bdr_vertices[k]);
            for (int d = 0; d != dim; ++d) {
              p_b[d] += v[d];
            }
          }
          for (int d = 0; d != dim; ++d) {
            p_b[d] /= ncorners;
          }
        }
        {
          mesh.GetElementVertices(e, evertices);
          const auto ncorners =
              mfem::Geometry::NumVerts[mesh.GetElementGeometry(e)];
          for (int k = 0; k != ncorners; ++k) {
            const auto* v = mesh.GetVertex(evertices[k]);
            for (int d = 0; d != dim; ++d) {
              p_e[d] += v[d];
            }
          }
          for (int d = 0; d != dim; ++d) {
            p_e[d] /= ncorners;
          }
        }
        // normal at the center of the reference domain of the boundary
        // element, computed as in mfem::BuildNormalConstraints
        mfem::IsoparametricTransformation ElTr;
        mesh.GetBdrElementTransformation(i, &ElTr);
        mfem::IntegrationPoint ip;
        switch (mesh.GetBdrElementGeometry(i)) {
          case mfem::Geometry::SEGMENT:
            ip.Set(0.5, 0.0, 0.0, 1.0);
            break;
          case mfem::Geometry::TRIANGLE:
            ip.Set(1.0 / 3.0, 1.0 / 3.0, 0.0, 1.0);
            break;
          case mfem::Geometry::SQUARE:
            ip.Set(0.5, 0.5, 0.0, 1.0);
            break;
          default:
            return "FractureSurfaceConstraint: the boundary check "
                   "does not support " +
                   std::string{
                       mfem::Geometry::Name[mesh.GetBdrElementGeometry(i)]} +
                   " boundary elements";
        }
        ElTr.SetIntPoint(&ip);
        mfem::Vector n(dim);
        mfem::CalcOrtho(ElTr.Jacobian(), n);
        // the normal is outward iff it points away from the interior of the
        // volume element, i.e. n . (p_e - p_b) < 0
        auto dot = real{};
        for (int d = 0; d != dim; ++d) {
          dot += n[d] * (p_e[d] - p_b[d]);
        }
        if (!(dot < 0.0)) {
          return "FractureSurfaceConstraint: the normal of boundary "
                 "element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") is not oriented outward";
        }
      }
      return {};
    }  // end of checkTrueOutwardBoundaries

    void checkTrueOutwardBoundariesDispatch(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        auto msg = checkTrueOutwardBoundaries<true>(fed, atts);
        // the result of the check must be the same on all the processes, else
        // the exception thrown by some processes would desynchronize the
        // computation
        const auto ok = isTrueOnAllProcesses(
            fed.getFiniteElementSpace<true>().GetComm(), msg.empty());
        if (!ok) {
          if (msg.empty()) {
            msg =
                "FractureSurfaceConstraint: the boundary check "
                "failed on one of the MPI processes";
          }
          raise(msg);
        }
#else  /* MFEM_USE_MPI */
        raise(
            "FractureSurfaceConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
        return;
      }
      auto msg = checkTrueOutwardBoundaries<false>(fed, atts);
      if (!msg.empty()) {
        raise(msg);
      }
    }  // end of checkTrueOutwardBoundariesDispatch

    /*!
     * \brief mirror of the canonical node number used by
     * mfem::BuildNormalConstraints
     * \param[in] fespace: finite element space
     * \param[in] dof: dof of the boundary element
     * \param[in] d: component of the dof
     * \return the true dof associated with the component `d` of the node, or
     * a negative number if the node is not owned by the process in parallel
     * computations
     */
    template <bool parallel>
    int canonical_node_number(FiniteElementSpace<parallel>& fespace,
                              int dof,
                              int d = 0) {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        auto& pfespace = static_cast<mfem::ParFiniteElementSpace&>(fespace);
        return pfespace.GetLocalTDofNumber(pfespace.DofToVDof(dof, d));
      } else {
        return fespace.DofToVDof(dof, d);
      }
#else
      return fespace.DofToVDof(dof, d);
#endif
    }  // end of canonical_node_number

    /*!
     * \brief collect the coordinates of the boundary node associated with
     * each candidate row
     * \param[in] fed: finite element discretization
     * \param[in] atts: identifiers of the constrained boundaries
     * \param[in] n_rows: number of candidate rows
     * \return the coordinates of the boundary node associated with each
     * candidate row
     * \throws std::runtime_error if the number of collected coordinates does
     * not match the number of candidate rows
     * \note the rows of mfem::BuildNormalConstraints are ordered per node,
     * identified by the canonical node number returned by
     * `canonical_node_number` (ascending), one row per boundary attribute of
     * the node (ascending). This function mirrors this ordering. The
     * coordinates of the boundary dofs are computed by transforming the
     * integration points of the boundary finite element, i.e. the locations
     * of its scalar dofs, exactly as done by mfem::BuildNormalConstraints
     */
    template <bool parallel>
    std::vector<mfem::Vector> collectRowCoordinates(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        const int n_rows) {
      auto& mesh = fed.getMesh<parallel>();
      // NOTE: `mfem::GetBdrElementTransformation` and
      // `mfem::FiniteElementSpace::GetBdrElementDofs` do not modify the finite
      // element space, they only read the mesh and the dof numbering, hence
      // the const_cast
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          fed.getFiniteElementSpace<parallel>());
      const auto dim = mesh.Dimension();
      // coordinates of the constrained boundary dofs, keyed by the canonical
      // node number
      std::map<int, mfem::Vector> dof_coordinates;
      auto bdr_dofs = mfem::Array<int>{};
      for (int i = 0; i != mesh.GetNBE(); ++i) {
        const int att = mesh.GetBdrAttribute(i);
        if (std::find(atts.begin(), atts.end(), att) == atts.end()) {
          continue;
        }
        auto* btr = fespace.GetBdrElementTransformation(i);
        const mfem::FiniteElement* fe = fespace.GetBE(i);
        const mfem::IntegrationRule& nodes = fe->GetNodes();
        fespace.GetBdrElementDofs(i, bdr_dofs);
        MFEM_VERIFY(bdr_dofs.Size() == nodes.Size(),
                    "Something wrong in finite element space!");
        for (int j = 0; j != bdr_dofs.Size(); ++j) {
          const int tdof =
              canonical_node_number<parallel>(fespace, bdr_dofs[j]);
          if (tdof < 0) {
            continue;
          }
          mfem::Vector x(dim);
          btr->Transform(nodes[j], x);
          dof_coordinates[tdof] = x;
        }
      }
      // mirroring the block structure of mfem::BuildNormalConstraints: each
      // canonical node defines a block and each boundary attribute of the node
      // adds a row
      std::map<int, int> dof_bconstraint;
      std::vector<std::map<int, int>> block_atts;
      for (const auto att : atts) {
        std::set<int> constrained_tdofs;
        for (int i = 0; i != mesh.GetNBE(); ++i) {
          if (mesh.GetBdrAttribute(i) != static_cast<int>(att)) {
            continue;
          }
          fespace.GetBdrElementDofs(i, bdr_dofs);
          for (const int k : bdr_dofs) {
            const int tdof = canonical_node_number<parallel>(fespace, k);
            if (tdof >= 0) {
              constrained_tdofs.insert(tdof);
            }
          }
        }
        for (const int tdof : constrained_tdofs) {
          const auto it = dof_bconstraint.find(tdof);
          if (it == dof_bconstraint.end()) {
            dof_bconstraint[tdof] = block_atts.size();
            block_atts.emplace_back();
          }
          block_atts[dof_bconstraint[tdof]].insert({static_cast<int>(att), 0});
        }
      }
      // the rows are ordered per canonical node (ascending) and, within a
      // node, per boundary attribute (ascending)
      std::vector<mfem::Vector> coordinates;
      coordinates.reserve(n_rows);
      for (const auto& [tdof, block] : dof_bconstraint) {
        const auto it = dof_coordinates.find(tdof);
        if (it == dof_coordinates.end()) {
          raise(
              "FractureSurfaceConstraint::collectRowCoordinates: internal "
              "error while matching the candidate rows with the coordinates "
              "of the constrained boundary nodes");
        }
        const auto n_atts = block_atts[block].size();
        for (int j = 0; j != n_atts; ++j) {
          coordinates.push_back(it->second);
        }
      }
      if (coordinates.size() != n_rows) {
        raise(
            "FractureSurfaceConstraint::collectRowCoordinates: internal "
            "error: the number of collected coordinates (" +
            std::to_string(coordinates.size()) +
            ") does not match the number of candidate rows (" +
            std::to_string(n_rows) + ")");
      }
      return coordinates;
    }  // end of collectRowCoordinates

    std::vector<mfem::Vector> collectRowCoordinatesDispatch(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        const int n_rows) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return collectRowCoordinates<true>(fed, atts, n_rows);
#else  /* MFEM_USE_MPI */
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      return collectRowCoordinates<false>(fed, atts, n_rows);
    }  // end of collectRowCoordinatesDispatch

  }  // end of anonymous namespace

  FractureSurfaceConstraint::FractureSurfaceConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        candidate_row_starts{},
        candidate_matrix(buildNormalConstraintsDispatch(
            fed, this->boundary_attributes, this->candidate_row_starts)),
        row_scales{},
        mesh_dimension{},
        row_coordinates{},
        row_gaps{},
        active_rows{},
        gap_function{},
        constraint_matrix{},
        row_starts{},
        constraint_rhs{},
        gap_work{} {
    // NOTE: members are initialized in declaration order, hence
    // `candidate_row_starts` is initialized before `candidate_matrix`, which
    // requires it
    // the scale factor of each candidate row is the norm of the row, i.e. the
    // local boundary element size times the norm of the unit normal
    const auto n_rows = this->candidate_matrix->Height();
    this->row_scales.resize(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      auto norm = real{};
      for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
        const auto v = this->candidate_matrix->GetRowEntries(r)[j];
        norm += v * v;
      }
      if (norm == 0.0) {
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: degenerate boundary "
            "element");
      }
      this->row_scales[r] = std::sqrt(norm);
    }
    // the direction of the inequality presumes that the normals are oriented
    // outward, which presupposes that the constrained boundary is a true
    // boundary, i.e. that each constrained boundary element belongs to a
    // unique volume element
    checkTrueOutwardBoundariesDispatch(fed, this->boundary_attributes);
    // coordinates of the boundary node associated with each candidate row,
    // used to evaluate the admissible maximal normal displacement
    this->mesh_dimension = getSpaceDimension(fed);
    this->row_coordinates =
        collectRowCoordinatesDispatch(fed, this->boundary_attributes, n_rows);
    // the admissible maximal normal displacement is zero until it is set with
    // the `addGap` method
    this->row_gaps.assign(n_rows, 0.0);
    // the active set is initially empty: the constraint is activated by the
    // active-set method implemented in `ConstrainedNewtonSolver`, starting
    // from an unconstrained trial solve
    this->active_rows.assign(n_rows, 0);
    this->rebuildExposedData();
  }  // end of
     // FractureSurfaceConstraint::FractureSurfaceConstraint

  FractureSurfaceConstraint::FractureSurfaceConstraint(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : FractureSurfaceConstraint(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategy(extractStrategy(may_throw, params));
  }  // end of
     // FractureSurfaceConstraint::FractureSurfaceConstraint

  void FractureSurfaceConstraint::rebuildExposedData() noexcept {
    const auto width = this->candidate_matrix->Width();
    auto n_active = 0;
    for (const auto a : this->active_rows) {
      n_active += a;
    }
    this->constraint_matrix =
        std::make_unique<mfem::SparseMatrix>(n_active, width);
    this->constraint_rhs.SetSize(n_active);
    this->row_starts.DeleteAll();
    this->row_starts.Append(0);
    auto new_row = 0;
    for (int k = 0; k + 1 != this->candidate_row_starts.Size(); ++k) {
      const auto first_row = this->candidate_row_starts[k];
      const auto last_row = this->candidate_row_starts[k + 1];
      if (last_row <= first_row) {
        // empty candidate block
        continue;
      }
      const auto block_first_row = new_row;
      for (int r = first_row; r != last_row; ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
          this->constraint_matrix->Add(
              new_row, this->candidate_matrix->GetRowColumns(r)[j],
              this->candidate_matrix->GetRowEntries(r)[j]);
        }
        ++new_row;
      }
      if (new_row > block_first_row) {
        // the candidate block contributes at least one active row, hence it
        // defines a block of the exposed constraint matrix
        this->row_starts.Append(new_row);
      }
    }
    this->constraint_matrix->Finalize();
    this->fillExposedRHS();
  }  // end of rebuildExposedData

  void FractureSurfaceConstraint::fillExposedRHS() noexcept {
    auto j = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (this->active_rows[r]) {
        this->constraint_rhs[j++] = this->row_gaps[r];
      }
    }
  }  // end of fillExposedRHS

  void FractureSurfaceConstraint::computeRowGaps(const real t) {
    if (!this->gap_function) {
      std::fill(this->row_gaps.begin(), this->row_gaps.end(), 0.0);
      return;
    }
    for (std::size_t r = 0; r != this->row_gaps.size(); ++r) {
      this->row_gaps[r] =
          this->row_scales[r] * this->gap_function(this->row_coordinates[r], t);
    }
  }  // end of computeRowGaps

  bool FractureSurfaceConstraint::updateConstraintValue(Context& ctx,
                                                        const real t) noexcept {
    try {
      // the admissible maximal normal displacement may depend on the time at
      // the end of the time step
      if (this->gap_function) {
        this->computeRowGaps(t);
        this->fillExposedRHS();
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateConstraintValue

  void FractureSurfaceConstraint::addGap(
      std::function<real(real, real, real)> gap) {
    if (this->mesh_dimension != 2) {
      raise(
          "FractureSurfaceConstraint::addGap: the gap function taking three "
          "arguments (x, y, t) is meant for two dimensional meshes, whereas "
          "the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->gap_function = [gap = std::move(gap)](const mfem::Vector& x,
                                                const real t) {
      return gap(x[0], x[1], t);
    };
    this->computeRowGaps(0.0);
    this->fillExposedRHS();
  }  // end of addGap

  void FractureSurfaceConstraint::addGap(
      std::function<real(real, real, real, real)> gap) {
    if (this->mesh_dimension != 3) {
      raise(
          "FractureSurfaceConstraint::addGap: the gap function taking four "
          "arguments (x, y, z, t) is meant for three dimensional meshes, "
          "whereas the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->gap_function = [gap = std::move(gap)](const mfem::Vector& x,
                                                const real t) {
      return gap(x[0], x[1], x[2], t);
    };
    this->computeRowGaps(0.0);
    this->fillExposedRHS();
  }  // end of addGap

  bool FractureSurfaceConstraint::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    try {
      // computing the gaps `h_i n_i . u` for all the candidate rows
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      // a node is added to the active set as soon as its gap
      // `n_i . u_i - gap_i` is greater than or equal to `-gap_tolerance`,
      // i.e. as soon as it is at contact or interpenetrating. Nodes already
      // in the active set are kept (the active set grows monotonically),
      // which prevents chattering
      auto changed = false;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        if (this->active_rows[r]) {
          continue;
        }
        const auto gap =
            (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
        if (gap >= -gap_tolerance) {
          this->active_rows[r] = 1;
          changed = true;
        }
      }
      if (changed) {
        this->rebuildExposedData();
      }
      return changed;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateActiveSet

  const mfem::SparseMatrix& FractureSurfaceConstraint::getConstraintMatrix()
      const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& FractureSurfaceConstraint::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& FractureSurfaceConstraint::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  bool FractureSurfaceConstraint::isUnilateral() const noexcept {
    return true;
  }  // end of isUnilateral

  const mfem::SparseMatrix*
  FractureSurfaceConstraint::getCandidateConstraintMatrix() const noexcept {
    return this->candidate_matrix.get();
  }  // end of getCandidateConstraintMatrix

  FractureSurfaceConstraint::~FractureSurfaceConstraint() = default;

}  // end of namespace mfem_mgis