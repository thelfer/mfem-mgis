/*!
 * \file   src/RigidBodyUnilateralContact.cxx
 * \brief  This file implements the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <cmath>
#include <limits>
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
#include "MFEMMGIS/RigidBodyUnilateralContact.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief tolerance on the gap `n_r,i . u_i - g_i(t)` used to decide
     * whether a node of the contacted boundary belongs to the active set
     */
    constexpr const auto gap_tolerance = real{1e-10};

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
                                               "Strategy", "FrictionModel"});
      if (contains(params, "Boundary") && contains(params, "Boundaries")) {
        raise(
            "RigidBodyUnilateralContact: both Boundary and "
            "Boundaries parameters specified");
      }
      if (!contains(params, "Boundary") && !contains(params, "Boundaries")) {
        raise(
            "RigidBodyUnilateralContact: no parameter named "
            "Boundary nor Boundaries given");
      }
      const auto& p = contains(params, "Boundary")
                          ? get(may_throw, params, "Boundary")
                          : get(may_throw, params, "Boundaries");
      return getBoundariesIdentifiers(may_throw, fed, p);
    }  // end of getBoundaryIdentifiers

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
              "RigidBodyUnilateralContact::"
              "RigidBodyUnilateralContact: boundary "
              "attribute " +
              std::to_string(atts[i]) + " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

    template <bool parallel>
    void checkNormalDisplacementDimensions(
        const FiniteElementDiscretization& fed) {
      const auto vdim = fed.getFiniteElementSpace<parallel>().GetVDim();
      const auto dimension = fed.getMesh<parallel>().Dimension();
      if (vdim != dimension) {
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: the vector dimension "
            "of the finite element space (" +
            std::to_string(vdim) +
            ") must be equal to the spatial "
            "dimension of the mesh (" +
            std::to_string(dimension) + ")");
      }
    }  // end of checkNormalDisplacementDimensions

    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraints(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        mfem::Array<int>& row_starts) {
      if (atts.empty()) {
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: at least one "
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
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: unsupported "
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
    }  // end of buildNormalConstraints

    /*!
     * \brief mirror of the canonical node number used by
     * mfem::BuildNormalConstraints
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
     * \brief collect the reference position and the degrees of freedom of the
     * boundary node associated with each candidate row
     * \param[in] fed: finite element discretization
     * \param[in] atts: identifiers of the contacted boundaries
     * \param[in] n_rows: number of candidate rows
     * \param[out] coordinates: reference position of the boundary node
     * associated with each candidate row
     * \param[out] dofs: degrees of freedom of the boundary node associated
     * with each candidate row, ordered by component
     * \throws std::runtime_error if the number of collected data does not
     * match the number of candidate rows
     * \note the rows of mfem::BuildNormalConstraints are ordered per node,
     * identified by the canonical node number returned by
     * `canonical_node_number` (ascending), one row per boundary attribute of
     * the node (ascending). This function mirrors this ordering. The
     * coordinates of the boundary dofs are computed by transforming the
     * integration points of the boundary finite element, i.e. the locations
     * of its scalar dofs, exactly as done by mfem::BuildNormalConstraints
     */
    template <bool parallel>
    void collectRowData(const FiniteElementDiscretization& fed,
                        const std::vector<size_type>& atts,
                        const int n_rows,
                        std::vector<mfem::Vector>& coordinates,
                        std::vector<std::vector<int>>& dofs) {
      auto& mesh = fed.getMesh<parallel>();
      // NOTE: the methods of the finite element space used here do not modify
      // it, they only read the mesh and the dof numbering, hence the const_cast
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          fed.getFiniteElementSpace<parallel>());
      const auto dim = mesh.Dimension();
      // data of the constrained boundary dofs, keyed by the canonical node
      // number
      std::map<int, mfem::Vector> node_coordinates;
      std::map<int, std::vector<int>> node_dofs;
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
          const int k = bdr_dofs[j];
          const int tdof = canonical_node_number<parallel>(fespace, k);
          if (tdof < 0) {
            continue;
          }
          mfem::Vector x(dim);
          btr->Transform(nodes[j], x);
          node_coordinates[tdof] = x;
          auto& nd = node_dofs[tdof];
          nd.resize(dim);
          for (int d = 0; d != dim; ++d) {
            nd[d] = canonical_node_number<parallel>(fespace, k, d);
          }
        }
      }
      // mirroring the block structure of mfem::BuildNormalConstraints: each
      // canonical node defines a block and each boundary attribute of the
      // node adds a row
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
      coordinates.reserve(n_rows);
      dofs.reserve(n_rows);
      for (const auto& [tdof, block] : dof_bconstraint) {
        const auto cit = node_coordinates.find(tdof);
        const auto dit = node_dofs.find(tdof);
        if (cit == node_coordinates.end() || dit == node_dofs.end()) {
          raise(
              "RigidBodyUnilateralContact::collectRowData: internal "
              "error while matching the candidate rows with the data of the "
              "contacted boundary nodes");
        }
        const auto n_atts = block_atts[block].size();
        for (int j = 0; j != n_atts; ++j) {
          coordinates.push_back(cit->second);
          dofs.push_back(dit->second);
        }
      }
      if (coordinates.size() != n_rows) {
        raise(
            "RigidBodyUnilateralContact::collectRowData: internal "
            "error: the number of collected data (" +
            std::to_string(coordinates.size()) +
            ") does not match the number of candidate rows (" +
            std::to_string(n_rows) + ")");
      }
    }  // end of collectRowData

    void collectRowDataDispatch(const FiniteElementDiscretization& fed,
                                const std::vector<size_type>& atts,
                                const int n_rows,
                                std::vector<mfem::Vector>& coordinates,
                                std::vector<std::vector<int>>& dofs) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        collectRowData<true>(fed, atts, n_rows, coordinates, dofs);
#else  /* MFEM_USE_MPI */
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
        return;
      }
      collectRowData<false>(fed, atts, n_rows, coordinates, dofs);
    }  // end of collectRowDataDispatch

    /*!
     * \brief check that the constrained boundaries are true boundaries whose
     * normals are oriented outward
     *
     * The orientation of the rigid body normal presumes that the boundary
     * normals are oriented outward, which presupposes that the
     * constrained boundary is a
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
            return "RigidBodyUnilateralContact: the boundary check "
                   "does not support " +
                   std::string{mfem::Geometry::Name[gt]} + " volume elements";
        }
      }

      // checking each constrained boundary element
      for (const int i : constrained_bdr) {
        const auto att = mesh.GetBdrAttribute(i);
        if (nb_volume_elements[i] == 0) {
          return "RigidBodyUnilateralContact: boundary element " +
                 std::to_string(i) + " (attribute " + std::to_string(att) +
                 ") does not belong to any volume element";
        }
        if (nb_volume_elements[i] > 1) {
          return "RigidBodyUnilateralContact: boundary element " +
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
            return "RigidBodyUnilateralContact: the boundary check "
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
          return "RigidBodyUnilateralContact: the normal of boundary "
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
                "RigidBodyUnilateralContact: the boundary check "
                "failed on one of the MPI processes";
          }
          raise(msg);
        }
#else  /* MFEM_USE_MPI */
        raise(
            "RigidBodyUnilateralContact: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
        return;
      }
      auto msg = checkTrueOutwardBoundaries<false>(fed, atts);
      if (!msg.empty()) {
        raise(msg);
      }
    }  // end of checkTrueOutwardBoundariesDispatch

  }  // end of anonymous namespace

  RigidBodyUnilateralContact::RigidBodyUnilateralContact(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        candidate_row_starts{},
        mesh_dimension{},
        true_vsize{},
        row_scales{},
        row_coordinates{},
        row_dofs{},
        row_boundary_normals{},
        candidate_matrix{},
        row_gaps{},
        row_sigmas{},
        active_rows{},
        surface_function{},
        surface_gradient{},
        constraint_matrix{},
        row_starts{},
        constraint_rhs{},
        gap_work{} {
    // NOTE: members are initialized in declaration order
    // the boundary normal rows built by mfem::BuildNormalConstraints provide
    // the scale factor of each row, the block structure and the outward unit
    // normal of the elastic boundary, used to orient the normal of the rigid
    // body outer surface
    auto boundary_normals = buildNormalConstraints(
        fed, this->boundary_attributes, this->candidate_row_starts);
    const auto n_rows = boundary_normals->Height();
    this->mesh_dimension = getSpaceDimension(fed);
    this->true_vsize = boundary_normals->Width();
    // the scale factor of each row is the norm of the boundary normal row,
    // i.e. the local boundary element size times the norm of the unit normal
    this->row_scales.resize(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      auto norm = real{};
      for (int j = 0; j != boundary_normals->RowSize(r); ++j) {
        const auto v = boundary_normals->GetRowEntries(r)[j];
        norm += v * v;
      }
      if (norm == 0.0) {
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: degenerate boundary "
            "element");
      }
      this->row_scales[r] = std::sqrt(norm);
    }
    // the orientation of the rigid body normal presumes that the boundary
    // normals are oriented outward, which presupposes that the contacted
    // boundary is a true boundary
    checkTrueOutwardBoundariesDispatch(fed, this->boundary_attributes);
    // reference position and degrees of freedom of the boundary node
    // associated with each candidate row
    collectRowDataDispatch(fed, this->boundary_attributes, n_rows,
                           this->row_coordinates, this->row_dofs);
    // shared state of the contacted nodes: a node shared with a boundary
    // element carrying another attribute has its tangential degree of
    // freedom prescribed by another constraint
    this->computeSharedRows(fed);
    // outward unit normal of the elastic boundary at each node
    this->row_boundary_normals.resize(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      auto& n_b = this->row_boundary_normals[r];
      n_b.SetSize(this->mesh_dimension);
      n_b = 0.0;
      for (int d = 0; d != this->mesh_dimension; ++d) {
        const auto col = this->row_dofs[r][d];
        for (int j = 0; j != boundary_normals->RowSize(r); ++j) {
          if (boundary_normals->GetRowColumns(r)[j] == col) {
            n_b[d] =
                boundary_normals->GetRowEntries(r)[j] / this->row_scales[r];
            break;
          }
        }
      }
    }
    // the candidate matrix is empty until the rigid body outer surface is
    // defined with `defineRigidBodyOuterSurface`
    this->candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(0, this->true_vsize);
    this->row_starts.Append(0);
  }  // end of
     // RigidBodyUnilateralContact::RigidBodyUnilateralContact

  void RigidBodyUnilateralContact::computeSharedRows(
      const FiniteElementDiscretization& fed) {
    this->row_shared.assign(this->row_dofs.size(), 0);
    // map each degree of freedom to the candidate row owning it
    std::map<int, std::size_t> row_of_dof;
    for (std::size_t r = 0; r != this->row_dofs.size(); ++r) {
      for (int d = 0; d != this->mesh_dimension; ++d) {
        row_of_dof[this->row_dofs[r][d]] = r;
      }
    }
    const std::set<size_type> own{this->boundary_attributes.begin(),
                                  this->boundary_attributes.end()};
    auto mark = [&row_of_dof, &own, this](const auto& fespace) {
      mfem::Array<int> dofs;
      for (int i = 0; i != fespace.GetNBE(); ++i) {
        if (own.contains(fespace.GetBdrAttribute(i))) {
          continue;
        }
        fespace.GetBdrElementDofs(i, dofs);
        for (const int dof : dofs) {
          const auto it = row_of_dof.find(dof);
          if (it != row_of_dof.end()) {
            this->row_shared[it->second] = 1;
          }
        }
      }
    };
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      mark(fed.getFiniteElementSpace<true>());
#else  /* MFEM_USE_MPI */
      raise(
          "RigidBodyUnilateralContact::computeSharedRows: unsupported "
          "parallel computations");
#endif /* MFEM_USE_MPI */
      return;
    }
    mark(fed.getFiniteElementSpace<false>());
  }  // end of computeSharedRows

  RigidBodyUnilateralContact::RigidBodyUnilateralContact(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : RigidBodyUnilateralContact(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategySpecifications(
        extractStrategySpecifications(may_throw, params));
    // the friction model is selected by the FrictionModel parameter, whose
    // value is a dictionary with a single key, the name of the friction
    // model, associated with a dictionary of the parameters of the model
    if (contains(params, "FrictionModel")) {
      const auto& fm = get<Parameters>(may_throw, params, "FrictionModel");
      const auto [model, model_parameters] =
          extractFactoryArgument(may_throw, fm);
      if (model != "Coulomb") {
        raise("invalid friction model '" + model + "': expected 'Coulomb'");
      }
      // the friction resolution method is selected by the optional Method
      // parameter of the model dictionary, FrictionForce by default
      auto method = std::string{"FrictionForce"};
      auto coefficient_found = false;
      auto regularization_found = false;
      auto stiffness_found = false;
      auto penalty_strategy_found = false;
      auto penalty_factor_found = false;
      auto acceleration_found = false;
      auto anderson_found = false;
      auto acceleration_params_found = false;
      auto uzawa_tolerance_found = false;
      for (const auto& [name, value] : model_parameters) {
        if (name == "TangentialMultiplier") {
          if (!is<std::string>(value)) {
            raise("the TangentialMultiplier parameter of the friction model '" +
                  model + "' must be a string");
          }
          this->friction_tangential_multiplier = get<std::string>(
              may_throw, model_parameters, "TangentialMultiplier");
          if (this->friction_tangential_multiplier != "Eliminated" &&
              this->friction_tangential_multiplier != "Prescribed") {
            raise("invalid TangentialMultiplier parameter '" +
                  this->friction_tangential_multiplier +
                  "': expected 'Eliminated' or 'Prescribed'");
          }
        } else if (name == "Method") {
          if (!is<std::string>(value)) {
            raise("the Method parameter of the friction model '" + model +
                  "' must be a string");
          }
          method = get<std::string>(may_throw, model_parameters, "Method");
          if (method != "FrictionForce" && method != "FixedMultiplier" &&
              method != "Regularized" && method != "SemiSmoothNewton" &&
              method != "PrimalDualActiveSet" &&
              method != "AugmentedLagrangian") {
            raise("invalid friction method '" + method +
                  "': expected 'FrictionForce', 'FixedMultiplier', "
                  "'Regularized', 'SemiSmoothNewton', "
                  "'PrimalDualActiveSet' or 'AugmentedLagrangian'");
          }
        } else if (name == "FrictionCoefficient") {
          if (!is<real>(value)) {
            raise("the FrictionCoefficient parameter must be a real");
          }
          const auto c =
              get<real>(may_throw, model_parameters, "FrictionCoefficient");
          if (c <= 0.0) {
            raise(
                "the FrictionCoefficient parameter must be strictly positive");
          }
          this->friction_coefficient = c;
          coefficient_found = true;
        } else if (name == "Regularization") {
          if (!is<real>(value)) {
            raise("the Regularization parameter must be a real");
          }
          const auto r =
              get<real>(may_throw, model_parameters, "Regularization");
          if (r <= 0.0) {
            raise("the Regularization parameter must be strictly positive");
          }
          this->regularization = r;
          regularization_found = true;
        } else if (name == "TangentialStiffness") {
          if (!is<real>(value)) {
            raise("the TangentialStiffness parameter must be a real");
          }
          const auto s =
              get<real>(may_throw, model_parameters, "TangentialStiffness");
          if (s <= 0.0) {
            raise(
                "the TangentialStiffness parameter must be strictly "
                "positive");
          }
          this->tangential_stiffness = s;
          stiffness_found = true;
        } else if (name == "PenaltyStrategy") {
          if (!is<std::string>(value)) {
            raise("the PenaltyStrategy parameter of the friction model '" +
                  model + "' must be a string");
          }
          this->friction_penalty_strategy =
              get<std::string>(may_throw, model_parameters, "PenaltyStrategy");
          if (this->friction_penalty_strategy != "Adaptive" &&
              this->friction_penalty_strategy != "FixedFactor") {
            raise("invalid PenaltyStrategy parameter '" +
                  this->friction_penalty_strategy +
                  "': expected 'Adaptive' or 'FixedFactor'");
          }
          penalty_strategy_found = true;
        } else if (name == "PenaltyFactor") {
          if (!is<real>(value)) {
            raise("the PenaltyFactor parameter must be a real");
          }
          const auto f =
              get<real>(may_throw, model_parameters, "PenaltyFactor");
          if (f <= 0.0) {
            raise("the PenaltyFactor parameter must be strictly positive");
          }
          this->penalty_factor = f;
          penalty_factor_found = true;
        } else if (name == "Acceleration") {
          if (!is<std::string>(value)) {
            raise("the Acceleration parameter of the friction model '" +
                  model + "' must be a string");
          }
          this->friction_acceleration =
              get<std::string>(may_throw, model_parameters, "Acceleration");
          // the valid acceleration algorithms: the factory returns a null
          // pointer for any other value, i.e. no acceleration
          static const std::vector<std::string> valid_accelerations{
              "None",   "CrossSecant", "UAnderson",    "Steffensen",
              "Secant", "AlternateSecant", "Alternate2Delta", "AlternateDelta2",
              "CrossedDelta2", "Crossed2Delta", "IronsTuck", "Castem"};
          if (std::find(valid_accelerations.begin(),
                        valid_accelerations.end(),
                        this->friction_acceleration) ==
              valid_accelerations.end()) {
            raise("invalid Acceleration parameter '" +
                  this->friction_acceleration +
                  "': expected 'None' or one of the acceleration algorithms");
          }
          acceleration_found = true;
        } else if (name == "AndersonMethodOrder" ||
                   name == "AndersonAlternance") {
          // the Anderson method order (the number of stored iterates combined)
          // and the alternance order (the mixing period) tune the UAnderson
          // acceleration; they are positive integers, read leniently (int or
          // double), and are only meaningful for the UAnderson acceleration,
          // checked below
          if (!is<real>(value)) {
            raise("the " + name +
                  " parameter of the friction model '" + model +
                  "' must be an integer");
          }
          const auto n = get<real>(may_throw, model_parameters, name);
          if (n < 1.0 || n != std::floor(n)) {
            raise("the " + name +
                  " parameter of the friction model '" + model +
                  "' must be an integer greater than or equal to one");
          }
          anderson_found = true;
        } else if (name == "AccelerationTrigger" ||
                   name == "AccelerationPeriod") {
          // the trigger and the period tune the acceleration algorithms
          // applying them; they are positive integers, read leniently (int or
          // double), the per-algorithm minimum being enforced by the
          // algorithm itself, and are only meaningful when an acceleration
          // algorithm is selected, checked below. The values are read by the
          // selected algorithm from the model parameters
          if (!is<real>(value)) {
            raise("the " + name +
                  " parameter of the friction model '" + model +
                  "' must be an integer");
          }
          const auto n = get<real>(may_throw, model_parameters, name);
          if (n < 1.0 || n != std::floor(n)) {
            raise("the " + name +
                  " parameter of the friction model '" + model +
                  "' must be an integer greater than or equal to one");
          }
          acceleration_params_found = true;
        } else if (name == "AccelerationEpsilon") {
          // the scale of the underlying iteration tolerance entering the
          // degeneracy guards of the extrapolation formulas; it is a strictly
          // positive real, read by the selected algorithm from the model
          // parameters, and is only meaningful when an acceleration algorithm
          // is selected, checked below
          if (!is<real>(value)) {
            raise("the AccelerationEpsilon parameter of the friction model '" +
                  model + "' must be a real");
          }
          const auto e =
              get<real>(may_throw, model_parameters, "AccelerationEpsilon");
          if (e <= 0.0) {
            raise(
                "the AccelerationEpsilon parameter must be strictly positive");
          }
          acceleration_params_found = true;
        } else if (name == "UzawaTolerance") {
          // the relative tolerance on the motion of the lagged reaction of the
          // outer Uzawa iteration of the AugmentedLagrangian method; it is a
          // strictly positive real and is only meaningful for that method,
          // checked below
          if (!is<real>(value)) {
            raise("the UzawaTolerance parameter of the friction model '" +
                  model + "' must be a real");
          }
          const auto t =
              get<real>(may_throw, model_parameters, "UzawaTolerance");
          if (t <= 0.0) {
            raise("the UzawaTolerance parameter must be strictly positive");
          }
          this->uzawa_tolerance = t;
          uzawa_tolerance_found = true;
        } else {
          raise("unknown parameter '" + name + "' of the friction model '" +
                model +
                "': expected 'Method', 'FrictionCoefficient', "
                "'TangentialMultiplier', 'Regularization', "
                "'TangentialStiffness', 'PenaltyStrategy', 'PenaltyFactor', "
                "'Acceleration', 'AndersonMethodOrder', 'AndersonAlternance', "
                "'AccelerationTrigger', 'AccelerationPeriod', "
                "'AccelerationEpsilon' and/or 'UzawaTolerance'");
        }
      }
      if (!coefficient_found) {
        raise(
            "the Coulomb friction model requires the FrictionCoefficient "
            "parameter");
      }
      // the Regularized friction resolution method smooths the friction cone
      // with the regularization parameter, which is therefore required
      if (method == "Regularized" && !regularization_found) {
        raise(
            "the Regularized friction resolution method requires the "
            "Regularization parameter");
      }
      // the PrimalDualActiveSet friction resolution method resolves the
      // friction state by the elastic-plastic predictor of the tangential
      // interface: the interface is an elastic spring of the tangential
      // stiffness yielding at the Coulomb bound, which is therefore required,
      // and the friction cone is smoothed by the regularization parameter to
      // make the Coulomb law differentiable at vanishing elastic slip, which
      // is therefore required as well
      if (method == "PrimalDualActiveSet" && !stiffness_found) {
        raise(
            "the PrimalDualActiveSet friction resolution method requires the "
            "TangentialStiffness parameter");
      }
      if (method == "PrimalDualActiveSet" && !regularization_found) {
        raise(
            "the PrimalDualActiveSet friction resolution method requires the "
            "Regularization parameter");
      }
      // the PenaltyStrategy and PenaltyFactor parameters are specific to the
      // AugmentedLagrangian friction resolution method
      if (method != "AugmentedLagrangian" &&
          (penalty_strategy_found || penalty_factor_found)) {
        raise(
            "the PenaltyStrategy and PenaltyFactor parameters of the "
            "friction model are only meaningful for the AugmentedLagrangian "
            "friction resolution method");
      }
      // the FixedFactor penalty strategy fixes the contact penalty parameters
      // at the PenaltyFactor times the element stiffness estimates, hence the
      // factor is required
      if (method == "AugmentedLagrangian" &&
          this->friction_penalty_strategy == "FixedFactor" &&
          !penalty_factor_found) {
        raise(
            "the FixedFactor penalty strategy of the AugmentedLagrangian "
            "friction resolution method requires the PenaltyFactor "
            "parameter");
      }
      // the PenaltyFactor parameter is only meaningful for the FixedFactor
      // penalty strategy
      if (penalty_factor_found &&
          this->friction_penalty_strategy != "FixedFactor") {
        raise(
            "the PenaltyFactor parameter requires the PenaltyStrategy "
            "parameter to be FixedFactor");
      }
      // the Acceleration parameter is specific to the AugmentedLagrangian
      // friction resolution method: it accelerates the outer Uzawa iteration
      // resolving the lagged reaction, which the other methods do not run
      if (method != "AugmentedLagrangian" &&
          acceleration_found && this->friction_acceleration != "None") {
        raise(
            "the Acceleration parameter of the friction model is only "
            "meaningful for the AugmentedLagrangian friction resolution "
            "method");
      }
      // the Anderson parameters tune the UAnderson acceleration: they are
      // only meaningful when it is selected
      if (anderson_found &&
          !(method == "AugmentedLagrangian" &&
            this->friction_acceleration == "UAnderson")) {
        raise(
            "the AndersonMethodOrder and AndersonAlternance parameters of the "
            "friction model are only meaningful for the UAnderson acceleration "
            "of the AugmentedLagrangian friction resolution method");
      }
      // the trigger, the period and the degeneracy scale tune the acceleration
      // algorithms: they are only meaningful when an acceleration is selected
      if (acceleration_params_found &&
          !(method == "AugmentedLagrangian" &&
            this->friction_acceleration != "None")) {
        raise(
            "the AccelerationTrigger, AccelerationPeriod and "
            "AccelerationEpsilon parameters of the friction model are only "
            "meaningful for the acceleration algorithms of the "
            "AugmentedLagrangian friction resolution method");
      }
      // the UzawaTolerance parameter sets the convergence criterion of the
      // outer Uzawa iteration of the AugmentedLagrangian method: it is only
      // meaningful for that method
      if (method != "AugmentedLagrangian" && uzawa_tolerance_found) {
        raise(
            "the UzawaTolerance parameter of the friction model is only "
            "meaningful for the AugmentedLagrangian friction resolution "
            "method");
      }
      this->friction_model = model;
      this->friction_method = method;
      // the fixed-point acceleration algorithm is created when an acceleration
      // is selected for the AugmentedLagrangian method; it reads its own
      // parameters from the friction model dictionary
      if (method == "AugmentedLagrangian" &&
          this->friction_acceleration != "None") {
        this->acceleration = make_acceleration_algorithm(
            this->friction_acceleration, model_parameters);
      }
    }
  }  // end of
     // RigidBodyUnilateralContact::RigidBodyUnilateralContact

  void RigidBodyUnilateralContact::defineRigidBodyOuterSurface(
      std::function<real(real, real, real)> f,
      std::function<real(real, real, real)> df_dx,
      std::function<real(real, real, real)> df_dy) {
    if (this->mesh_dimension != 2) {
      raise(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions taking three arguments (x, y, t) are meant for "
          "two dimensional meshes, whereas the spatial dimension of the "
          "mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->surface_function = [f = std::move(f)](const mfem::Vector& x,
                                                const real t) {
      return f(x[0], x[1], t);
    };
    this->surface_gradient.resize(2);
    this->surface_gradient[0] = [df_dx = std::move(df_dx)](
                                    const mfem::Vector& x, const real t) {
      return df_dx(x[0], x[1], t);
    };
    this->surface_gradient[1] = [df_dy = std::move(df_dy)](
                                    const mfem::Vector& x, const real t) {
      return df_dy(x[0], x[1], t);
    };
    this->surface_shape_is_fixed = false;
    this->buildCandidateRows();
  }  // end of defineRigidBodyOuterSurface

  void RigidBodyUnilateralContact::defineRigidBodyOuterSurface(
      std::function<real(real, real, real, real)> f,
      std::function<real(real, real, real, real)> df_dx,
      std::function<real(real, real, real, real)> df_dy,
      std::function<real(real, real, real, real)> df_dz) {
    if (this->mesh_dimension != 3) {
      raise(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions taking four arguments (x, y, z, t) are meant "
          "for three dimensional meshes, whereas the spatial dimension of "
          "the mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->surface_function = [f = std::move(f)](const mfem::Vector& x,
                                                const real t) {
      return f(x[0], x[1], x[2], t);
    };
    this->surface_gradient.resize(3);
    this->surface_gradient[0] = [df_dx = std::move(df_dx)](
                                    const mfem::Vector& x, const real t) {
      return df_dx(x[0], x[1], x[2], t);
    };
    this->surface_gradient[1] = [df_dy = std::move(df_dy)](
                                    const mfem::Vector& x, const real t) {
      return df_dy(x[0], x[1], x[2], t);
    };
    this->surface_gradient[2] = [df_dz = std::move(df_dz)](
                                    const mfem::Vector& x, const real t) {
      return df_dz(x[0], x[1], x[2], t);
    };
    this->surface_shape_is_fixed = false;
    this->buildCandidateRows();
  }  // end of defineRigidBodyOuterSurface

  void RigidBodyUnilateralContact::defineRigidBodyOuterSurfaceWithFixedShape(
      std::function<real(real, real, real)> f,
      std::function<real(real, real, real)> df_dx,
      std::function<real(real, real, real)> df_dy) {
    if (this->mesh_dimension != 2) {
      raise(
          "RigidBodyUnilateralContact::"
          "defineRigidBodyOuterSurfaceWithFixedShape: the "
          "surface functions taking three arguments (x, y, t) are meant for "
          "two dimensional meshes, whereas the spatial dimension of the "
          "mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->surface_function = [f = std::move(f)](const mfem::Vector& x,
                                                const real t) {
      return f(x[0], x[1], t);
    };
    this->surface_gradient.resize(2);
    this->surface_gradient[0] = [df_dx = std::move(df_dx)](
                                    const mfem::Vector& x, const real t) {
      return df_dx(x[0], x[1], t);
    };
    this->surface_gradient[1] = [df_dy = std::move(df_dy)](
                                    const mfem::Vector& x, const real t) {
      return df_dy(x[0], x[1], t);
    };
    this->surface_shape_is_fixed = true;
    this->buildCandidateRows();
  }  // end of defineRigidBodyOuterSurfaceWithFixedShape

  void RigidBodyUnilateralContact::defineRigidBodyOuterSurfaceWithFixedShape(
      std::function<real(real, real, real, real)> f,
      std::function<real(real, real, real, real)> df_dx,
      std::function<real(real, real, real, real)> df_dy,
      std::function<real(real, real, real, real)> df_dz) {
    if (this->mesh_dimension != 3) {
      raise(
          "RigidBodyUnilateralContact::"
          "defineRigidBodyOuterSurfaceWithFixedShape: the "
          "surface functions taking four arguments (x, y, z, t) are meant "
          "for three dimensional meshes, whereas the spatial dimension of "
          "the mesh is " +
          std::to_string(this->mesh_dimension));
    }
    this->surface_function = [f = std::move(f)](const mfem::Vector& x,
                                                const real t) {
      return f(x[0], x[1], x[2], t);
    };
    this->surface_gradient.resize(3);
    this->surface_gradient[0] = [df_dx = std::move(df_dx)](
                                    const mfem::Vector& x, const real t) {
      return df_dx(x[0], x[1], x[2], t);
    };
    this->surface_gradient[1] = [df_dy = std::move(df_dy)](
                                    const mfem::Vector& x, const real t) {
      return df_dy(x[0], x[1], x[2], t);
    };
    this->surface_gradient[2] = [df_dz = std::move(df_dz)](
                                    const mfem::Vector& x, const real t) {
      return df_dz(x[0], x[1], x[2], t);
    };
    this->surface_shape_is_fixed = true;
    this->buildCandidateRows();
  }  // end of defineRigidBodyOuterSurfaceWithFixedShape

  void RigidBodyUnilateralContact::buildCandidateRows() {
    const auto n_rows = static_cast<int>(this->row_scales.size());
    this->candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(n_rows, this->true_vsize);
    this->row_sigmas.resize(n_rows);
    this->row_contact_normals.resize(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      this->row_contact_normals[r].SetSize(this->mesh_dimension);
      const auto& x = this->row_coordinates[r];
      // gradient of the rigid body outer surface at the initial time, used
      // to define the contact normal, which is frozen (small sliding
      // linearization)
      auto grad = mfem::Vector(this->mesh_dimension);
      auto grad_norm = real{};
      for (int d = 0; d != this->mesh_dimension; ++d) {
        grad[d] = this->surface_gradient[d](x, 0.0);
        grad_norm += grad[d] * grad[d];
      }
      grad_norm = std::sqrt(grad_norm);
      if (grad_norm == 0.0) {
        raise(
            "RigidBodyUnilateralContact::buildCandidateRows: the gradient "
            "of the rigid body outer surface vanishes at one of the "
            "contacted boundary nodes");
      }
      // the normal of the rigid body outer surface is oriented so that it is
      // aligned with the outward normal of the elastic boundary, which makes
      // the initial gap positive
      auto dot = real{};
      for (int d = 0; d != this->mesh_dimension; ++d) {
        dot += grad[d] * this->row_boundary_normals[r][d];
      }
      if (dot == 0.0) {
        raise(
            "RigidBodyUnilateralContact::buildCandidateRows: the gradient "
            "of the rigid body outer surface is orthogonal to the normal "
            "of the elastic boundary at one of the contacted boundary "
            "nodes");
      }
      const auto sigma = dot > 0.0 ? 1.0 : -1.0;
      this->row_sigmas[r] = sigma;
      for (int d = 0; d != this->mesh_dimension; ++d) {
        const auto nr = sigma * grad[d] / grad_norm;
        this->row_contact_normals[r][d] = nr;
        if (nr != 0.0) {
          this->candidate_matrix->Add(r, this->row_dofs[r][d],
                                      this->row_scales[r] * nr);
        }
      }
    }
    this->candidate_matrix->Finalize();
    // the active set is initially empty: the constraint is activated by the
    // active-set method implemented in `ConstrainedNewtonSolver`, starting
    // from an unconstrained trial solve
    this->row_gaps.assign(n_rows, 0.0);
    this->active_rows.assign(n_rows, 0);
    this->buildTangents();
    this->computeRowGaps(0.0);
    this->rebuildExposedData();
  }  // end of buildCandidateRows

  void RigidBodyUnilateralContact::buildTangents() {
    const auto n_rows = static_cast<int>(this->row_scales.size());
    const auto n_tangents = static_cast<int>(this->mesh_dimension - 1);
    this->row_tangents.resize(n_rows);
    this->sticking_rows.assign(n_rows, 1);
    this->row_at_rest.assign(n_rows, 0);
    this->row_stick_locks.resize(n_rows);
    this->row_friction_targets.resize(n_rows);
    this->row_friction_forces.resize(n_rows);
    this->row_slip_directions.resize(n_rows);
    this->row_plastic_slip.resize(n_rows);
    this->row_pending_plastic_slip.resize(n_rows);
    this->row_previous_displacements.resize(n_rows);
    this->row_al_reactions.resize(n_rows);
    this->row_al_previous_reactions.resize(n_rows);
    this->row_al_previous_penetration.assign(n_rows, 0.0);
    this->row_al_previous_slips.resize(n_rows);
    this->row_al_frozen_branch.assign(n_rows, 0);
    this->row_al_normal_penalty.assign(n_rows, 0.0);
    this->row_al_tangential_penalty.assign(n_rows, 0.0);
    this->row_al_normal_stiffness.assign(n_rows, 0.0);
    this->row_al_tangential_stiffness.assign(n_rows, 0.0);
    this->row_restick_probed.assign(n_rows, 0);
    this->predictor_active_row_count = 0;
    for (int r = 0; r != n_rows; ++r) {
      this->row_stick_locks[r].assign(n_tangents, 0.0);
      this->row_friction_targets[r].assign(n_tangents, 0.0);
      this->row_friction_forces[r].SetSize(this->mesh_dimension);
      this->row_friction_forces[r] = 0.0;
      this->row_slip_directions[r].SetSize(this->mesh_dimension);
      this->row_slip_directions[r] = 0.0;
      this->row_plastic_slip[r].SetSize(this->mesh_dimension);
      this->row_plastic_slip[r] = 0.0;
      this->row_pending_plastic_slip[r].SetSize(this->mesh_dimension);
      this->row_pending_plastic_slip[r] = 0.0;
      this->row_previous_displacements[r].SetSize(this->mesh_dimension);
      this->row_previous_displacements[r] = 0.0;
      this->row_al_reactions[r].SetSize(this->mesh_dimension);
      this->row_al_reactions[r] = 0.0;
      this->row_al_previous_reactions[r].SetSize(this->mesh_dimension);
      this->row_al_previous_reactions[r] = 0.0;
      this->row_al_previous_slips[r].SetSize(this->mesh_dimension);
      this->row_al_previous_slips[r] = 0.0;
      this->buildRowTangent(r);
    }
  }  // end of buildTangents

  void RigidBodyUnilateralContact::buildRowTangent(int r) {
    const auto& n = this->row_contact_normals[r];
    const auto n_tangents = static_cast<int>(this->mesh_dimension - 1);
    this->row_tangents[r].resize(n_tangents);
    if (n_tangents == 1) {
      this->row_tangents[r][0] = mfem::Vector{-n[1], n[0]};
      return;
    }
    // the first tangent is the cross product of the contact normal with
    // the coordinate axis the least aligned with it, the second tangent is
    // its cross product with the contact normal: the basis is orthonormal
    // and deterministic
    int axis = 0;
    auto least = std::abs(n[0]);
    for (int d = 1; d != this->mesh_dimension; ++d) {
      if (std::abs(n[d]) < least) {
        least = std::abs(n[d]);
        axis = d;
      }
    }
    auto e = mfem::Vector(this->mesh_dimension);
    e = 0.0;
    e[axis] = 1.0;
    auto& t0 = this->row_tangents[r][0];
    t0.SetSize(this->mesh_dimension);
    for (int d = 0; d != this->mesh_dimension; ++d) {
      t0[d] =
          n[(d + 1) % this->mesh_dimension] *
              e[(d + 2) % this->mesh_dimension] -
          n[(d + 2) % this->mesh_dimension] * e[(d + 1) % this->mesh_dimension];
    }
    auto norm = real{};
    for (int d = 0; d != this->mesh_dimension; ++d) {
      norm += t0[d] * t0[d];
    }
    norm = std::sqrt(norm);
    for (int d = 0; d != this->mesh_dimension; ++d) {
      t0[d] /= norm;
    }
    auto& t1 = this->row_tangents[r][1];
    t1.SetSize(this->mesh_dimension);
    for (int d = 0; d != this->mesh_dimension; ++d) {
      t1[d] = n[(d + 1) % this->mesh_dimension] *
                  t0[(d + 2) % this->mesh_dimension] -
              n[(d + 2) % this->mesh_dimension] *
                  t0[(d + 1) % this->mesh_dimension];
    }
  }  // end of buildRowTangent

  void RigidBodyUnilateralContact::refreshSurfaceNormals(const real t) {
    const auto n_rows = static_cast<int>(this->row_scales.size());
    if (n_rows == 0) {
      return;
    }
    // the normals are re-evaluated from the surface derivatives at the end of
    // the time step: when the shape of the rigid body and the derivatives of
    // its outer surface do not depend on time, they are identical to the
    // current ones and nothing is rebuilt
    std::vector<mfem::Vector> new_normals(n_rows);
    std::vector<real> new_sigmas(n_rows);
    auto changed = false;
    for (int r = 0; r != n_rows; ++r) {
      const auto& x = this->row_coordinates[r];
      auto grad = mfem::Vector(this->mesh_dimension);
      auto grad_norm = real{};
      for (int d = 0; d != this->mesh_dimension; ++d) {
        grad[d] = this->surface_gradient[d](x, t);
        grad_norm += grad[d] * grad[d];
      }
      grad_norm = std::sqrt(grad_norm);
      if (grad_norm == 0.0) {
        raise(
            "RigidBodyUnilateralContact::refreshSurfaceNormals: the gradient "
            "of the rigid body outer surface vanishes at one of the contacted "
            "boundary nodes");
      }
      // the normal of the rigid body outer surface is oriented so that it is
      // aligned with the outward normal of the elastic boundary, as in
      // buildCandidateRows
      auto dot = real{};
      for (int d = 0; d != this->mesh_dimension; ++d) {
        dot += grad[d] * this->row_boundary_normals[r][d];
      }
      if (dot == 0.0) {
        raise(
            "RigidBodyUnilateralContact::refreshSurfaceNormals: the gradient "
            "of the rigid body outer surface is orthogonal to the normal of "
            "the elastic boundary at one of the contacted boundary nodes");
      }
      const auto sigma = dot > 0.0 ? 1.0 : -1.0;
      new_sigmas[r] = sigma;
      new_normals[r].SetSize(this->mesh_dimension);
      for (int d = 0; d != this->mesh_dimension; ++d) {
        new_normals[r][d] = sigma * grad[d] / grad_norm;
      }
      if (!changed) {
        for (int d = 0; d != this->mesh_dimension; ++d) {
          if (new_normals[r][d] != this->row_contact_normals[r][d]) {
            changed = true;
            break;
          }
        }
      }
    }
    if (!changed) {
      return;
    }
    // the normals changed: the candidate rows and the tangents are rebuilt
    // from them; the active set and the friction states are preserved
    for (int r = 0; r != n_rows; ++r) {
      this->row_contact_normals[r] = new_normals[r];
      this->row_sigmas[r] = new_sigmas[r];
    }
    this->candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(n_rows, this->true_vsize);
    for (int r = 0; r != n_rows; ++r) {
      for (int d = 0; d != this->mesh_dimension; ++d) {
        const auto nr = this->row_contact_normals[r][d];
        if (nr != 0.0) {
          this->candidate_matrix->Add(r, this->row_dofs[r][d],
                                      this->row_scales[r] * nr);
        }
      }
    }
    this->candidate_matrix->Finalize();
    for (int r = 0; r != n_rows; ++r) {
      this->buildRowTangent(r);
    }
    this->rebuildExposedData();
  }  // end of refreshSurfaceNormals

  void RigidBodyUnilateralContact::computeRowGaps(const real t) {
    if (!this->surface_function) {
      return;
    }
    for (std::size_t r = 0; r != this->row_gaps.size(); ++r) {
      const auto& x = this->row_coordinates[r];
      auto grad_norm = real{};
      for (int d = 0; d != this->mesh_dimension; ++d) {
        const auto g = this->surface_gradient[d](x, t);
        grad_norm += g * g;
      }
      grad_norm = std::sqrt(grad_norm);
      if (grad_norm == 0.0) {
        raise(
            "RigidBodyUnilateralContact::computeRowGaps: the gradient of "
            "the rigid body outer surface vanishes at one of the contacted "
            "boundary nodes");
      }
      // the gap is the distance between the node and the rigid body outer
      // surface, measured along the oriented normal of the surface, and is
      // positive as long as the node does not penetrate the rigid body
      const auto f = this->surface_function(x, t);
      this->row_gaps[r] =
          -this->row_scales[r] * this->row_sigmas[r] * f / grad_norm;
    }
  }  // end of computeRowGaps

  bool RigidBodyUnilateralContact::updateConstraintValue(
      Context& ctx, const real t) noexcept {
    try {
      if (!this->surface_function) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::updateConstraintValue: the rigid "
            "body outer surface must be defined with "
            "defineRigidBodyOuterSurface before the constraint is used");
        return false;
      }
      // when the shape of the rigid body and the derivatives of its outer
      // surface depend on time, the contact normals are refreshed at the
      // beginning of the time step
      if (!this->surface_shape_is_fixed) {
        this->refreshSurfaceNormals(t);
      }
      // the gap may depend on the time at the end of the time step
      this->computeRowGaps(t);
      this->fillExposedRHS();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateConstraintValue

  bool RigidBodyUnilateralContact::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    try {
      // computing the gaps `h_i n_r,i . u_i` for all the candidate rows
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      // a node is added to the active set as soon as its gap
      // `n_r,i . u_i - g_i` is greater than or equal to `-gap_tolerance`,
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
          if (this->hasFriction() && this->friction_method != "Regularized" &&
              this->friction_method != "AugmentedLagrangian") {
            // the contacted node sticks to the rigid body, unless its
            // tangential degree of freedom is shared with a boundary element
            // carrying another attribute: it is prescribed by another
            // constraint, hence the node slips and carries the saturated
            // friction force. The tangential displacement of a sticking node
            // is locked at the value it has when it enters the active set,
            // by the tangential rows exposed along with its normal row
            this->sticking_rows[r] = !this->row_shared[r];
            if (this->sticking_rows[r]) {
              mfem::Vector u_node(this->mesh_dimension);
              for (int d = 0; d != this->mesh_dimension; ++d) {
                u_node[d] = u[this->row_dofs[r][d]];
              }
              for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
                auto lock = real{};
                for (int d = 0; d != this->mesh_dimension; ++d) {
                  lock += this->row_tangents[r][k][d] * u_node[d];
                }
                this->row_stick_locks[r][k] = lock;
              }
            }
          }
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

  bool RigidBodyUnilateralContact::releaseTensileRows(
      Context& ctx, const mfem::Vector& row_multipliers) noexcept {
    try {
      if (!this->surface_function) {
        // the constraint data has not been built yet: nothing to release
        return false;
      }
      // the largest absolute normal multiplier over the active rows, used to
      // scale the release tolerance so that it is independent of the problem
      // size
      auto lambda_scale = real{0.0};
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto nr = this->exposed_normal_rows[r];
        if (nr < 0 || nr >= row_multipliers.Size()) {
          continue;
        }
        lambda_scale = std::max(lambda_scale, std::abs(row_multipliers[nr]));
      }
      if (lambda_scale == 0.0) {
        return false;
      }
      // contact cannot pull: a node whose normal multiplier is tensile must
      // lift off. The release threshold is a fraction of the largest normal
      // multiplier, so that it is independent of the problem size. It is kept
      // well above the numerical noise of the linear and nonlinear solves,
      // which can render the multiplier of a marginally contacted node
      // slightly negative, and above the tension which arises during the
      // active-set iterations on nodes which are held in contact by the
      // discretization rather than by the friction law: releasing such nodes
      // would remove a support the resolution needs, whereas the genuine
      // lift-off of a strongly tensile node is recovered
      constexpr const auto release_fraction = real(0.1);
      const auto threshold = release_fraction * lambda_scale;
      auto released = false;
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto nr = this->exposed_normal_rows[r];
        if (nr < 0 || nr >= row_multipliers.Size()) {
          continue;
        }
        if (row_multipliers[nr] < -threshold) {
          // the node lifts off: it leaves the active set and its friction
          // state is reset, since a detached node carries no friction force
          this->active_rows[r] = 0;
          this->sticking_rows[r] = 0;
          released = true;
        }
      }
      if (released) {
        this->rebuildExposedData();
      }
      return released;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of releaseTensileRows

  bool RigidBodyUnilateralContact::updateContactStiffnessEstimates(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& diag) noexcept {
    try {
      if (!this->hasFriction() ||
          this->friction_method != "AugmentedLagrangian") {
        return true;
      }
      // the contact stiffness estimates of the augmented Lagrangian method:
      // the normal estimate is the normal contraction of the diagonal and
      // the tangential estimate the tangential contraction, under the
      // assumption that the diagonal dominates the off-diagonal couplings of
      // the node degrees of freedom. The estimates upper bound the condensed
      // contact stiffnesses seen through the constraint: they are the initial
      // and ceiling values of the adaptive penalty parameters, see
      // updateFrictionState. A non positive estimate would invert the
      // direction of the corresponding Uzawa update: the estimates are
      // clamped at zero. The diagonal is supplied by the caller, which
      // extracts it from the sequential or the parallel jacobian
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        const auto& n_r = this->row_contact_normals[r];
        auto k_n = real{};
        auto k_t = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          const auto k_dd = diag[this->row_dofs[r][d]];
          k_n += n_r[d] * n_r[d] * k_dd;
          k_t += (real{1.0} - n_r[d] * n_r[d]) * k_dd;
        }
        // the tangential contraction is the trace of the diagonal over the
        // tangent plane, i.e. the sum over the (mesh_dimension - 1) tangential
        // channels, while the tangential penalty parameter is applied per
        // channel (the tangential traction and its tangent are component
        // wise): the estimate is divided by the number of tangential channels
        // to be a per channel estimate. In a two dimensional mesh there is a
        // single tangential channel and the division is a no-op
        const auto n_tangential_channels =
            static_cast<real>(std::max(this->mesh_dimension - 1, 1));
        this->row_al_normal_stiffness[r] = std::max(k_n, real{0.0});
        this->row_al_tangential_stiffness[r] =
            std::max(k_t / n_tangential_channels, real{0.0});
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateContactStiffnessEstimates

  bool RigidBodyUnilateralContact::exposesTangentialRows(int r) const noexcept {
    if (!this->hasFriction()) {
      return false;
    }
    if (this->friction_method == "FrictionForce" ||
        (this->friction_method == "SemiSmoothNewton" &&
         this->friction_tangential_multiplier == "Eliminated") ||
        (this->friction_method == "PrimalDualActiveSet" &&
         this->friction_resolution_phase ==
             FrictionResolutionPhase::Refinement)) {
      // a sticking node exposes the tangential rows locking its tangential
      // displacement; a slipping node exposes none: for FrictionForce the
      // friction is a lagged external load, for SemiSmoothNewton the
      // tangential multiplier is eliminated from the equilibrium and replaced
      // by the saturated friction force coupled to the normal multiplier, for
      // the refinement phase of PrimalDualActiveSet the same eliminated
      // structure resolves the friction active set
      return this->sticking_rows[r] != 0;
    }
    if (this->friction_method != "FixedMultiplier" &&
        !(this->friction_method == "SemiSmoothNewton" &&
          this->friction_tangential_multiplier == "Prescribed")) {
      // the Regularized method differentiates the friction law directly, the
      // predictor phase of the PrimalDualActiveSet method applies the smooth
      // cone friction force and the AugmentedLagrangian method applies the
      // contact reaction as an external load: none of them exposes a
      // tangential row
      return false;
    }
    // FixedMultiplier and SemiSmoothNewton with the Prescribed treatment: the
    // tangential rows are exposed for every non shared active node: the
    // multiplier of the slipping nodes is prescribed, the sticking nodes keep
    // their tangential row as an equality
    return this->active_rows[r] != 0 && this->row_shared[r] == 0;
  }  // end of exposesTangentialRows

  void RigidBodyUnilateralContact::rebuildExposedData() noexcept {
    // the AugmentedLagrangian friction resolution method exposes no row: the
    // contact reaction is resolved by the Uzawa iteration of the method and
    // applied as an external load, hence the constraint contributes no row
    // to the coupled system and the resolution reduces to the Newton solve
    // of the equilibrium of the primary degrees of freedom
    const auto exposes_rows = !(this->hasFriction() &&
                                this->friction_method == "AugmentedLagrangian");
    const auto width = this->candidate_matrix->Width();
    auto n_active = 0;
    if (exposes_rows) {
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        ++n_active;
        if (this->exposesTangentialRows(r)) {
          // a sticking node exposes the tangential rows locking its
          // tangential displacement, in addition to its normal row
          n_active += this->row_tangents[r].size();
        }
      }
    }
    this->constraint_matrix =
        std::make_unique<mfem::SparseMatrix>(n_active, width);
    this->constraint_rhs.SetSize(n_active);
    this->exposed_candidate_rows.resize(n_active);
    this->exposed_normal_rows.assign(this->active_rows.size(), -1);
    this->row_first_tangent_row.assign(this->active_rows.size(), -1);
    this->row_starts.DeleteAll();
    this->row_starts.Append(0);
    if (exposes_rows) {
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
          this->exposed_candidate_rows[new_row] = r;
          this->exposed_normal_rows[r] = new_row;
          ++new_row;
          if (this->exposesTangentialRows(r)) {
            this->row_first_tangent_row[r] = new_row;
            for (const auto& t : this->row_tangents[r]) {
              for (int d = 0; d != this->mesh_dimension; ++d) {
                const auto v = this->row_scales[r] * t[d];
                if (v != 0.0) {
                  this->constraint_matrix->Add(new_row, this->row_dofs[r][d],
                                               v);
                }
              }
              this->exposed_candidate_rows[new_row] = r;
              ++new_row;
            }
          }
        }
        if (new_row > block_first_row) {
          // the candidate block contributes at least one active row, hence
          // it defines a block of the exposed constraint matrix
          this->row_starts.Append(new_row);
        }
      }
    }
    this->constraint_matrix->Finalize();
    this->fillExposedRHS();
  }  // end of rebuildExposedData

  void RigidBodyUnilateralContact::fillExposedRHS() noexcept {
    if (this->hasFriction() && this->friction_method == "AugmentedLagrangian") {
      // no exposed row: see rebuildExposedData
      return;
    }
    auto j = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      this->constraint_rhs[j++] = this->row_gaps[r];
      if (this->exposesTangentialRows(r)) {
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          // the tangential rows are scaled by the boundary element scale of
          // the node, hence their right-hand side is the locked tangential
          // displacement times the scale
          this->constraint_rhs[j++] =
              this->row_scales[r] * this->row_stick_locks[r][k];
        }
      }
    }
  }  // end of fillExposedRHS

  bool RigidBodyUnilateralContact::addFrictionContribution(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& u_ref,
      const mfem::Vector& normal_multipliers,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian) noexcept {
    try {
      if (this->hasFriction() &&
          this->friction_method == "AugmentedLagrangian") {
        // the augmented Lagrangian traction of the standard nested Uzawa
        // method: the contact reaction is the elastic predictor of the lagged
        // multipliers, projected by the decoupled return mapping of the
        // Coulomb law, evaluated at the CURRENT estimate of the solution
        // during each internal solve (the multipliers are lagged, the traction
        // is not): the normal part is the clamp of the augmented pressure
        // (open when non positive), the tangential part is the trial traction
        // projected onto the Coulomb disk (stick inside, radial return onto
        // the boundary outside). The traction enters the residual with the
        // conjugate sign convention of the KKT system it replaces (its normal
        // component is aligned with the contact normal, which points at the
        // rigid body), and its consistent tangent -- the algorithmic tangent
        // of the return mapping, chained through the penetration (the contact
        // normal) and the tangential slip increment (the tangent plane
        // projector) -- is added to the jacobian, so that the internal Newton
        // iteration absorbs the traction/solution feedback. The tangent is
        // unsymmetric in the slip regime (non associative friction): the
        // bound couples the gap to the tangential traction and the slip
        // direction depends on the trial traction
        const auto mu = this->friction_coefficient;
        // the row values h n . u, for the penetration of each candidate row
        this->gap_work.SetSize(this->candidate_matrix->Height());
        this->candidate_matrix->Mult(u, this->gap_work);
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          const auto& n_r = this->row_contact_normals[r];
          const int dim = this->mesh_dimension;
          // the penetration (positive = penetrating) and the tangential slip
          // increment since the reference state of the resolution
          const auto pen =
              (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
          mfem::Vector du(dim), du_t(dim);
          auto du_n = real{};
          for (int d = 0; d != dim; ++d) {
            du[d] = u[this->row_dofs[r][d]] - u_ref[this->row_dofs[r][d]];
            du_n += du[d] * n_r[d];
          }
          for (int d = 0; d != dim; ++d) {
            du_t[d] = du[d] - du_n * n_r[d];
          }
          // the lagged multipliers: the normal component and the tangential
          // part of the stored residual-conjugate reaction
          const auto& lam = this->row_al_reactions[r];
          auto lam_n = real{};
          for (int d = 0; d != dim; ++d) {
            lam_n += lam[d] * n_r[d];
          }
          // the contact penalty parameters: in the FixedFactor strategy of
          // the bibliography they are proportional to the element stiffness
          // estimates of the row, in the Adaptive strategy they are the
          // penalty sampled from the contact compliance
          const auto eps_n =
              this->friction_penalty_strategy == "FixedFactor"
                  ? this->penalty_factor * this->row_al_normal_stiffness[r]
                  : this->row_al_normal_penalty[r];
          const auto eps_s =
              this->friction_penalty_strategy == "FixedFactor"
                  ? this->penalty_factor * this->row_al_tangential_stiffness[r]
                  : this->row_al_tangential_penalty[r];
          // the decoupled return mapping: the normal clamp, then the tangential
          // projection onto the Coulomb disk of radius mu*r_n
          const auto r_hat_n = lam_n + eps_n * pen;
          mfem::Vector r_hat_s(dim), r_s(dim), t(dim);
          for (int d = 0; d != dim; ++d) {
            r_hat_s[d] = lam[d] - lam_n * n_r[d] + eps_s * du_t[d];
          }
          auto q = real{};
          for (int d = 0; d != dim; ++d) {
            q += r_hat_s[d] * r_hat_s[d];
          }
          q = std::sqrt(q);
          // the traction and its algorithmic tangent, by state:
          // f_pen[d] = d t[d]/d pen, g[d][e] = d t[d]/d du_t[e], and the dof
          // level tangent is (f_pen[d] - gdot[d])*n_r[e] + g[d][e] with
          // gdot[d] = sum_e g[d][e]*n_r[e] (the chain rule through pen and
          // du_t); the tangent is accumulated only in the active states
          auto f_pen = std::vector<real>(dim, 0.0);
          auto g =
              std::vector<std::vector<real>>(dim, std::vector<real>(dim, 0.0));
          auto r_n = real{0.0};
          if (r_hat_n > 0.0) {
            // active contact: the normal traction is the augmented pressure
            r_n = r_hat_n;
            // the tangential partition: in the FixedFactor strategy of the
            // bibliography it is the LIVE test on the current predictor
            // (semismooth Newton); in the Adaptive strategy it is the FROZEN
            // branch of the last update of the friction state, so that the
            // internal Newton iteration sees a smooth traction (the branch
            // switches of the generalized Jacobian are not stabilized against
            // the elastic coupling at the marginal stick/slip front of the
            // adaptive penalty). The q > 0 guard covers the degenerate zero
            // predictor of the slip formula
            const auto slip =
                this->friction_penalty_strategy == "FixedFactor"
                    ? (q > mu * r_n && q > 0.0)
                    : (this->row_al_frozen_branch[r] != 0 && q > 0.0);
            if (slip) {
              // slip: the radial return onto the disk boundary
              for (int d = 0; d != dim; ++d) {
                r_s[d] = mu * r_n * r_hat_s[d] / q;
              }
              // d r_n/d pen = eps_n; d r_s/d pen = mu eps_n r_hat_s/q;
              // d r_s/d du_t = mu r_n eps_s (I - r_hat r_hat^T/q^2)/q
              for (int d = 0; d != dim; ++d) {
                f_pen[d] = eps_n * n_r[d] + mu * eps_n * r_hat_s[d] / q;
                for (int e = 0; e != dim; ++e) {
                  g[d][e] = mu * r_n * eps_s *
                            ((d == e ? 1.0 : 0.0) -
                             r_hat_s[d] * r_hat_s[e] / (q * q)) /
                            q;
                }
              }
            } else {
              // stick: the trial traction lies within the disk
              r_s = r_hat_s;
              // d r_n/d pen = eps_n; d r_s/d du_t = eps_s I
              for (int d = 0; d != dim; ++d) {
                f_pen[d] = eps_n * n_r[d];
                g[d][d] = eps_s;
              }
            }
          }
          // the open state (r_hat_n <= 0) leaves the traction and the tangent
          // at zero
          // the traction in component space and its residual contribution
          for (int d = 0; d != dim; ++d) {
            t[d] = r_n * n_r[d] + r_s[d];
            residual[this->row_dofs[r][d]] += t[d];
          }
          // the consistent tangent: (f_pen[d] - gdot[d])*n_r[e] + g[d][e]
          for (int d = 0; d != dim; ++d) {
            auto gdot = real{};
            for (int e = 0; e != dim; ++e) {
              gdot += g[d][e] * n_r[e];
            }
            const auto fd = f_pen[d] - gdot;
            for (int e = 0; e != dim; ++e) {
              const auto v = fd * n_r[e] + g[d][e];
              if (v != 0.0) {
                jacobian.Add(this->row_dofs[r][d], this->row_dofs[r][e], v);
              }
            }
          }
        }
        return true;
      }
      if (this->hasFriction() && this->friction_method == "FrictionForce") {
        // the friction force is lagged across the internal solves: it is
        // applied as a constant external load during each internal solve and
        // refreshed by updateFrictionState, hence it has no tangent
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r] || this->sticking_rows[r]) {
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            residual[this->row_dofs[r][d]] += this->row_friction_forces[r][d];
          }
        }
        return true;
      }
      if (this->hasFriction() && this->friction_method == "SemiSmoothNewton" &&
          this->friction_tangential_multiplier == "Eliminated") {
        // the tangential multiplier of a slipping node is eliminated from
        // the equilibrium: the saturated friction force, the friction bound
        // mu*lambda_N applied along the slip direction, is applied as an
        // external load coupled with the normal multiplier, hence it has no
        // tangent in the reduced jacobian: the coupling with the normal
        // multiplier is collected by addFrictionEquilibriumCouplings
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r] || this->sticking_rows[r]) {
            continue;
          }
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            residual[this->row_dofs[r][d]] += this->friction_coefficient *
                                              normal_multipliers[nr] *
                                              this->row_slip_directions[r][d];
          }
        }
        return true;
      }
      if (this->hasFriction() &&
          this->friction_method == "PrimalDualActiveSet" &&
          this->friction_resolution_phase ==
              FrictionResolutionPhase::Refinement) {
        // primal-dual active-set refinement of the PrimalDualActiveSet
        // method: the tangential multiplier of a slipping node is eliminated
        // from the equilibrium, as for the SemiSmoothNewton method with the
        // Eliminated treatment of the tangential multipliers: the saturated
        // friction force -- the Coulomb bound mu*lambda_N clamped at zero,
        // applied along the slip direction -- is applied as an external load
        // coupled with the normal multiplier, hence it has no tangent in the
        // reduced jacobian: the coupling with the normal multiplier is
        // collected by addFrictionEquilibriumCouplings
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r] || this->sticking_rows[r]) {
            continue;
          }
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          const auto bound = this->friction_coefficient *
                             std::max(normal_multipliers[nr], real{0.0});
          for (int d = 0; d != this->mesh_dimension; ++d) {
            residual[this->row_dofs[r][d]] +=
                bound * this->row_slip_directions[r][d];
          }
        }
        return true;
      }
      if (this->hasFriction() &&
          this->friction_method == "PrimalDualActiveSet" &&
          this->friction_resolution_phase ==
              FrictionResolutionPhase::Predictor) {
        // elastic-plastic predictor of the PrimalDualActiveSet method: the
        // tangential interface is an elastic spring yielding at the Coulomb
        // bound mu*lambda_N. The friction force is the smooth cone of the
        // elastic slip, the elastic slip being the total tangential slip
        // minus the plastic slip accumulated by the node; the plastic slip
        // absorbs the excess of the trial force over the bound, see
        // updateFrictionState. The force and its algorithmic tangent are
        // added to the residual and to the jacobian, so that the Newton
        // iteration differentiates it, see issue #551
        const auto mu = this->friction_coefficient;
        const auto n_exposed =
            static_cast<int>(this->exposed_candidate_rows.size());
        for (int j = 0; j != n_exposed; ++j) {
          const int r = this->exposed_candidate_rows[j];
          // the normal contact multiplier of the exposed row
          const auto lambda_N = normal_multipliers[j];
          // the node displacement and the total tangential slip, i.e. the
          // tangential component of the displacement with respect to the
          // frozen contact normal
          mfem::Vector u_node(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            u_node[d] = u[this->row_dofs[r][d]];
          }
          const auto& n_r = this->row_contact_normals[r];
          auto normal_disp = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_disp += u_node[d] * n_r[d];
          }
          mfem::Vector s(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s[d] = u_node[d] - normal_disp * n_r[d];
          }
          // elastic predictor: the elastic slip is the total slip minus the
          // plastic slip accumulated by the node
          mfem::Vector s_el(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s_el[d] = s[d] - this->row_plastic_slip[r][d];
          }
          // the friction bound is the Coulomb bound mu*lambda_N of the normal
          // contact force: it is clamped at zero so that a node carried by a
          // non positive normal force -- which occurs during the Newton
          // iterations, the predictor warm start being allowed to undershoot
          // -- carries no friction and contributes no negative tangent, the
          // same as the plastic corrector of updateFrictionState
          const auto bound = mu * std::max(lambda_N, real{0.0});
          // the friction force is the smooth cone of the elastic slip: the
          // bound along the elastic slip direction, scaled by the ratio of
          // the elastic slip norm to the regularized norm. The cone is
          // differentiable at vanishing elastic slip -- unlike the sharp
          // saturation, which is the source of the period-2 chatter under
          // slip reversal -- and saturates at the Coulomb bound for a large
          // elastic slip. It opposes the slip and is added to the residual as
          // an external load; its consistent tangent is added to the jacobian
          const auto eps = this->regularization;
          auto s_el_sq = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s_el_sq += s_el[d] * s_el[d];
          }
          const auto denom = std::sqrt(s_el_sq + eps * eps);
          const auto denom3 = denom * denom * denom;
          for (int d1 = 0; d1 != this->mesh_dimension; ++d1) {
            const auto col1 = this->row_dofs[r][d1];
            residual[col1] += bound * s_el[d1] / denom;
            for (int d2 = 0; d2 != this->mesh_dimension; ++d2) {
              const auto col2 = this->row_dofs[r][d2];
              const auto P = (d1 == d2 ? 1.0 : 0.0) - n_r[d1] * n_r[d2];
              const auto tangent =
                  bound * (P / denom - s_el[d1] * s_el[d2] / denom3);
              jacobian.Add(col1, col2, tangent);
            }
          }
        }
        return true;
      }
      // the FixedMultiplier method prescribes the saturated traction
      // through the multiplier of the tangential rows, which enters the
      // equilibrium through the term M^T lambda, hence nothing is added
      // here; only the Regularized method contributes its force and its
      // tangent to the residual and to the jacobian
      if (this->friction_method != "Regularized") {
        return true;
      }
      const auto mu = this->friction_coefficient;
      const auto eps = this->regularization;
      const auto n_exposed =
          static_cast<int>(this->exposed_candidate_rows.size());
      for (int j = 0; j != n_exposed; ++j) {
        const int r = this->exposed_candidate_rows[j];
        // the normal contact multiplier of the exposed row
        const auto lambda_N = normal_multipliers[j];
        // the node displacement and the slip, i.e. the tangential component
        // of the displacement with respect to the frozen contact normal
        mfem::Vector u_node(this->mesh_dimension);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          u_node[d] = u[this->row_dofs[r][d]];
        }
        const auto& n_r = this->row_contact_normals[r];
        auto normal_disp = 0.0;
        for (int d = 0; d != this->mesh_dimension; ++d) {
          normal_disp += u_node[d] * n_r[d];
        }
        mfem::Vector s(this->mesh_dimension);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          s[d] = u_node[d] - normal_disp * n_r[d];
        }
        auto s_sq = 0.0;
        for (int d = 0; d != this->mesh_dimension; ++d) {
          s_sq += s[d] * s[d];
        }
        const auto denom = std::sqrt(s_sq + eps * eps);
        const auto denom3 = denom * denom * denom;
        // the friction force opposes the slip and saturates at mu*lambda_N;
        // it is added to the residual as an external load and its consistent
        // tangent to the jacobian, so that the Newton iteration
        // differentiates it, see issue #547
        for (int d1 = 0; d1 != this->mesh_dimension; ++d1) {
          const auto col1 = this->row_dofs[r][d1];
          residual[col1] += mu * lambda_N * s[d1] / denom;
          for (int d2 = 0; d2 != this->mesh_dimension; ++d2) {
            const auto col2 = this->row_dofs[r][d2];
            const auto P = (d1 == d2 ? 1.0 : 0.0) - n_r[d1] * n_r[d2];
            jacobian.Add(col1, col2,
                         mu * lambda_N * (P / denom - s[d1] * s[d2] / denom3));
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of addFrictionContribution

  bool RigidBodyUnilateralContact::addFrictionEquilibriumCouplings(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& normal_multipliers,
      mfem::Array<int>& normal_rows,
      mfem::Array<int>& cols,
      mfem::Array<real>& coeffs) noexcept {
    try {
      if (this->friction_method == "PrimalDualActiveSet" &&
          this->friction_resolution_phase ==
              FrictionResolutionPhase::Refinement) {
        // refinement phase of the PrimalDualActiveSet method: the saturated
        // friction force applied to a slipping node is the clamped Coulomb
        // bound mu*lambda_N along the slip direction, hence the coupled
        // system carries its derivative with respect to the normal
        // multiplier -- mu times the slip direction -- in the transpose of
        // the lifted multiplier matrix, as for the SemiSmoothNewton method
        // with the Eliminated treatment of the tangential multipliers
        const auto mu = this->friction_coefficient;
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r] || this->sticking_rows[r]) {
            continue;
          }
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          if (std::max(normal_multipliers[nr], real{0.0}) <= 0.0) {
            // a node carried by a non positive normal force carries no
            // friction and no coupling
            continue;
          }
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_rows.Append(nr);
            cols.Append(this->row_dofs[r][d]);
            coeffs.Append(mu * this->row_slip_directions[r][d]);
          }
        }
        return true;
      }
      if (this->friction_method == "PrimalDualActiveSet" &&
          this->friction_resolution_phase ==
              FrictionResolutionPhase::Predictor) {
        // the friction force of the elastic-plastic predictor is the smooth
        // cone of the elastic slip scaled by the Coulomb bound mu*lambda_N:
        // it depends on the normal multiplier, hence the coupled system
        // carries the derivative of the force with respect to the normal
        // multiplier in the transpose of the lifted multiplier matrix, as
        // for the SemiSmoothNewton method with the Eliminated treatment of
        // the tangential multipliers
        const auto mu = this->friction_coefficient;
        const auto n_exposed =
            static_cast<int>(this->exposed_candidate_rows.size());
        for (int j = 0; j != n_exposed; ++j) {
          const int r = this->exposed_candidate_rows[j];
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          const auto lambda_N = normal_multipliers[j];
          const auto bound = mu * std::max(lambda_N, real{0.0});
          if (bound <= 0.0) {
            // a node carried by a non positive normal force carries no
            // friction and no coupling
            continue;
          }
          // the elastic slip, as in the force law
          mfem::Vector u_node(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            u_node[d] = u[this->row_dofs[r][d]];
          }
          const auto& n_r = this->row_contact_normals[r];
          auto normal_disp = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_disp += u_node[d] * n_r[d];
          }
          mfem::Vector s_el(this->mesh_dimension);
          auto s_el_sq = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s_el[d] =
                u_node[d] - normal_disp * n_r[d] - this->row_plastic_slip[r][d];
            s_el_sq += s_el[d] * s_el[d];
          }
          // the smooth cone force is the bound times the elastic slip over
          // the regularized norm: it depends on the normal multiplier for
          // every exposed row, and its derivative with respect to the normal
          // multiplier is mu times the elastic slip over the regularized norm
          const auto eps = this->regularization;
          const auto denom = std::sqrt(s_el_sq + eps * eps);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_rows.Append(nr);
            cols.Append(this->row_dofs[r][d]);
            coeffs.Append(mu * s_el[d] / denom);
          }
        }
        return true;
      }
      if (this->friction_method == "Regularized") {
        // the friction force of the Regularized method is the smooth cone of
        // the slip scaled by the Coulomb bound mu*lambda_N: it depends on the
        // normal multiplier, hence the coupled system carries the derivative
        // of the force with respect to the normal multiplier, mu times the
        // slip over the regularized norm, in the transpose of the lifted
        // multiplier matrix, as for the SemiSmoothNewton method with the
        // Eliminated treatment of the tangential multipliers. Without this
        // coupling the Newton iteration differentiates the force with respect
        // to the displacement but not with respect to the normal multiplier,
        // and the feedback between the friction force and the normal force is
        // resolved by the outer iteration only
        const auto mu = this->friction_coefficient;
        const auto eps = this->regularization;
        const auto n_exposed =
            static_cast<int>(this->exposed_candidate_rows.size());
        for (int j = 0; j != n_exposed; ++j) {
          const int r = this->exposed_candidate_rows[j];
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          // the slip, as in the force law: the tangential component of the
          // displacement with respect to the frozen contact normal
          mfem::Vector u_node(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            u_node[d] = u[this->row_dofs[r][d]];
          }
          const auto& n_r = this->row_contact_normals[r];
          auto normal_disp = real{0.0};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_disp += u_node[d] * n_r[d];
          }
          mfem::Vector s(this->mesh_dimension);
          auto s_sq = real{0.0};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s[d] = u_node[d] - normal_disp * n_r[d];
            s_sq += s[d] * s[d];
          }
          const auto denom = std::sqrt(s_sq + eps * eps);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_rows.Append(nr);
            cols.Append(this->row_dofs[r][d]);
            coeffs.Append(mu * s[d] / denom);
          }
        }
        return true;
      }
      if (this->friction_method != "SemiSmoothNewton" ||
          this->friction_tangential_multiplier != "Eliminated") {
        return true;
      }
      const auto mu = this->friction_coefficient;
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r] || this->sticking_rows[r]) {
          continue;
        }
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          continue;
        }
        // the saturated friction force applied to the node is the friction
        // bound mu*lambda_N along the slip direction: its derivative with
        // respect to the normal multiplier is mu times the slip direction
        for (int d = 0; d != this->mesh_dimension; ++d) {
          normal_rows.Append(nr);
          cols.Append(this->row_dofs[r][d]);
          coeffs.Append(mu * this->row_slip_directions[r][d]);
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of addFrictionEquilibriumCouplings

  bool RigidBodyUnilateralContact::updateFrictionState(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& u_ref,
      const mfem::Vector& multipliers,
      bool& changed,
      bool& moved) noexcept {
    try {
      changed = false;
      moved = false;
      if (this->friction_method == "AugmentedLagrangian") {
        // outer Uzawa update of the standard nested augmented Lagrangian
        // method: the lagged multipliers are replaced by the return-mapped
        // traction evaluated at the solution of the last internal solve, with
        // the same decoupled return mapping as addFrictionContribution (the
        // normal clamp, then the tangential projection onto the Coulomb disk).
        // At the fixed point the multipliers equal the traction, the gap is
        // exactly closed (the augmented Lagrangian enforces the normal
        // constraint exactly within the outer tolerance, unlike the penalty
        // method) and the active-set loop stops when the multipliers stop
        // moving. The penalty parameters are adaptive: the contact compliance
        // is sampled from the reaction differences and the state differences
        // (penetration, tangential slip increment) across two updates -- the
        // condensed contact stiffness seen through the constraint is the
        // relevant scale of the Uzawa iteration and the diagonal estimates of
        // updateContactStiffnessEstimates overshoot it by the mesh scale
        // factor -- and the parameters are set to the inverse of the sampled
        // compliance, clamped by the diagonal estimates. For a linear
        // structure the sample is exact, whatever the parameters are; for a
        // nonlinear structure it is a secant, as a quasi-Newton iteration on
        // the contact stiffness
        const auto mu = this->friction_coefficient;
        // relative tolerance on the variation of the multipliers: the
        // active-set loop iterates while the multipliers move, so that the
        // Uzawa iteration converges to a fixed point; it is the UzawaTolerance
        // parameter of the friction model, 1e-9 by default
        const auto multiplier_tolerance = this->uzawa_tolerance;
        // initial fraction of the contact stiffness estimates: a small fraction
        // is stable (the iteration contracts) and the first compliance sample
        // sets the parameter to the inverse of the sampled compliance
        constexpr const auto initial_penalty_fraction = real{0.01};
        // the outer update counter drives the acceleration trigger and is
        // reset at the beginning of the time step
        ++this->al_outer_iteration;
        const auto al_dim = this->mesh_dimension;
        const auto al_psz =
            static_cast<int>(this->active_rows.size()) * al_dim;
        // the lagged reaction and the return-mapped reaction, flattened over
        // the candidate rows: the fixed-point acceleration operates on the
        // whole reaction state
        mfem::Vector al_lambda(al_psz);
        mfem::Vector al_lambda_new(al_psz);
        // the row values h n . u, for the penetration of each candidate row
        this->gap_work.SetSize(this->candidate_matrix->Height());
        this->candidate_matrix->Mult(u, this->gap_work);
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          const auto& n_r = this->row_contact_normals[r];
          const int dim = this->mesh_dimension;
          const auto pen =
              (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
          // the tangential slip increment since the reference state
          mfem::Vector du(dim), du_t(dim);
          auto du_n = real{};
          for (int d = 0; d != dim; ++d) {
            du[d] = u[this->row_dofs[r][d]] - u_ref[this->row_dofs[r][d]];
            du_n += du[d] * n_r[d];
          }
          for (int d = 0; d != dim; ++d) {
            du_t[d] = du[d] - du_n * n_r[d];
          }
          // the lagged multipliers: the normal component and the tangential
          // part of the stored residual-conjugate reaction
          auto& lam = this->row_al_reactions[r];
          auto lam_n = real{};
          for (int d = 0; d != dim; ++d) {
            lam_n += lam[d] * n_r[d];
          }
          // adaptive penalty parameters: the reaction and state differences
          // across two updates sample the contact compliance. Both sides of
          // each sample are differences: the compliance is the response of
          // the STATE to the reaction, and the state levels (the penetration
          // and the slip increment) carry the driving terms of the resolution,
          // which dominate the reaction-induced part for a nearly settled row
          // and would bias the sample. The sampling is skipped in the
          // FixedFactor strategy of the bibliography, where the penalty is
          // fixed and proportional to the element stiffness estimates
          if (this->friction_penalty_strategy != "FixedFactor") {
            mfem::Vector dr(dim), dr_t(dim);
            auto dr_n = real{};
            auto dr_t_sq = real{};
            for (int d = 0; d != dim; ++d) {
              dr[d] = lam[d] - this->row_al_previous_reactions[r][d];
              dr_n += dr[d] * n_r[d];
              dr_t[d] = dr[d] - dr_n * n_r[d];
              dr_t_sq += dr_t[d] * dr_t[d];
            }
            const auto d_pen = pen - this->row_al_previous_penetration[r];
            mfem::Vector d_du_t(dim);
            for (int d = 0; d != dim; ++d) {
              d_du_t[d] = du_t[d] - this->row_al_previous_slips[r][d];
            }
            auto lam_t_sq = real{};
            for (int d = 0; d != dim; ++d) {
              const auto v = lam[d] - lam_n * n_r[d];
              lam_t_sq += v * v;
            }
            if (std::abs(dr_n) > 1e-6 * std::max(real{1.0}, std::abs(lam_n))) {
              const auto c_n = -d_pen / dr_n;
              if (c_n > 0.0) {
                this->row_al_normal_penalty[r] =
                    std::min(real{1.0} / c_n, this->row_al_normal_stiffness[r]);
              }
            }
            // the tangential compliance sample is only meaningful for a
            // sticking row: the reaction of a slipping row is slaved to the
            // normal force (r_t = mu*r_n*u_hat), so its reaction difference
            // measures the normal-force leakage per unit slip and not the
            // tangential compliance -- a contaminated sample that biases the
            // penalty low. The frozen branch of the previous update gates
            // the sample (open rows are excluded by the motion gate below)
            if (this->row_al_frozen_branch[r] == 0 &&
                std::sqrt(dr_t_sq) >
                    1e-6 * std::max(real{1.0}, std::sqrt(lam_t_sq))) {
              auto dr_d_du_t = real{};
              for (int d = 0; d != dim; ++d) {
                dr_d_du_t += dr_t[d] * d_du_t[d];
              }
              const auto c_t = -dr_d_du_t / dr_t_sq;
              if (c_t > 0.0) {
                this->row_al_tangential_penalty[r] = std::min(
                    real{1.0} / c_t, this->row_al_tangential_stiffness[r]);
              }
            }
          }
          if (this->row_al_normal_penalty[r] <= 0.0) {
            this->row_al_normal_penalty[r] =
                initial_penalty_fraction * this->row_al_normal_stiffness[r];
          }
          if (this->row_al_tangential_penalty[r] <= 0.0) {
            this->row_al_tangential_penalty[r] =
                initial_penalty_fraction * this->row_al_tangential_stiffness[r];
          }
          this->row_al_normal_penalty[r] = std::min(
              this->row_al_normal_penalty[r], this->row_al_normal_stiffness[r]);
          this->row_al_tangential_penalty[r] =
              std::min(this->row_al_tangential_penalty[r],
                       this->row_al_tangential_stiffness[r]);
          // the decoupled return mapping at the converged solution: the new
          // multipliers are the return-mapped traction, with the same penalty
          // selection as the internal solves (FixedFactor: proportional to
          // the element stiffness estimates; Adaptive: the sampled penalty)
          const auto eps_n =
              this->friction_penalty_strategy == "FixedFactor"
                  ? this->penalty_factor * this->row_al_normal_stiffness[r]
                  : this->row_al_normal_penalty[r];
          const auto eps_s =
              this->friction_penalty_strategy == "FixedFactor"
                  ? this->penalty_factor * this->row_al_tangential_stiffness[r]
                  : this->row_al_tangential_penalty[r];
          const auto r_hat_n = lam_n + eps_n * pen;
          mfem::Vector r_hat_s(dim), lam_new(dim);
          for (int d = 0; d != dim; ++d) {
            r_hat_s[d] = lam[d] - lam_n * n_r[d] + eps_s * du_t[d];
          }
          auto q = real{};
          for (int d = 0; d != dim; ++d) {
            q += r_hat_s[d] * r_hat_s[d];
          }
          q = std::sqrt(q);
          auto r_n = real{0.0};
          auto diag_state = 0;  // 0 open, 1 stick, 2 slip
          if (r_hat_n > 0.0) {
            r_n = r_hat_n;
            const auto Phi = q - mu * r_n;
            diag_state = (Phi > 0.0 && q > 0.0) ? 2 : 1;
            for (int d = 0; d != dim; ++d) {
              const auto r_s_d = (Phi > 0.0 && q > 0.0)
                                     ? mu * r_n * r_hat_s[d] / q
                                     : r_hat_s[d];
              lam_new[d] = r_n * n_r[d] + r_s_d;
            }
          } else {
            // open: no contact, no friction
            lam_new = 0.0;
          }
          // freeze the tangential partition evaluated at the converged
          // solution: the internal solves of the next updates use it (the
          // live test is evaluated here, once per outer update, and never
          // within an internal solve)
          this->row_al_frozen_branch[r] = (diag_state == 2) ? 1 : 0;
          // detect the motion of the multipliers across the updates
          auto max_diff = real{};
          auto max_abs = real{1.0};
          for (int d = 0; d != dim; ++d) {
            max_diff = std::max(max_diff, std::abs(lam_new[d] - lam[d]));
            max_abs = std::max(max_abs, std::abs(lam_new[d]));
          }
          if (max_diff > multiplier_tolerance * max_abs) {
            moved = true;
          }
          // the previous state of the row: the multipliers used by this update
          // and the state sampled by the next update. The return-mapped
          // reaction is stored in the flattened state: the write-back of the
          // lagged reaction is deferred until the acceleration has been run on
          // the whole reaction state
          for (int d = 0; d != dim; ++d) {
            this->row_al_previous_reactions[r][d] = lam[d];
            this->row_al_previous_slips[r][d] = du_t[d];
            al_lambda_new[static_cast<std::size_t>(r) * dim + d] = lam_new[d];
          }
          this->row_al_previous_penetration[r] = pen;
        }
        // the lagged reaction of the next internal solve: the accelerated
        // reaction when an acceleration is selected and the iteration still
        // moves, the return-mapped reaction otherwise. The return-mapped
        // reaction lies within the Coulomb cone by construction, while the
        // accelerated reaction is an affine combination and may lie outside
        // it: it is a pure iteration device, projected back by the return
        // mapping of the next update. When the iteration has settled, the
        // return-mapped reaction is stored, so that the reaction read by the
        // user lies within the cone
        if (this->acceleration && moved) {
          for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
            for (int d = 0; d != al_dim; ++d) {
              const auto idx = static_cast<std::size_t>(r) * al_dim + d;
              al_lambda[idx] = this->row_al_reactions[r][d];
            }
          }
          mfem::Vector al_lambda_acc(al_psz);
          this->acceleration->execute(al_lambda, al_lambda_new, al_lambda_acc,
                                      this->al_outer_iteration);
          for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
            for (int d = 0; d != al_dim; ++d) {
              const auto idx = static_cast<std::size_t>(r) * al_dim + d;
              this->row_al_reactions[r][d] = al_lambda_acc[idx];
            }
          }
        } else {
          for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
            for (int d = 0; d != al_dim; ++d) {
              const auto idx = static_cast<std::size_t>(r) * al_dim + d;
              this->row_al_reactions[r][d] = al_lambda_new[idx];
            }
          }
        }
        // the exposed constraint data is never rebuilt: the method exposes no
        // row, see rebuildExposedData
        return true;
      }
      if (this->friction_method == "PrimalDualActiveSet" &&
          this->friction_resolution_phase ==
              FrictionResolutionPhase::Predictor) {
        // elastic-plastic predictor phase of the PrimalDualActiveSet method:
        // return mapping of the tangential interface. The plastic slip
        // accumulated by each active node is committed at the solution of the
        // last internal solve, and the active-set loop iterates while the
        // friction force moves, so that the plastic slip converges to a fixed
        // point. The predictor exposes no tangential row, hence the exposed
        // constraint data is never rebuilt while the predictor runs
        const auto mu = this->friction_coefficient;
        const auto kt = this->tangential_stiffness;
        // relative tolerance on the variation of the friction force: the
        // active-set loop iterates while the force moves, so that it
        // converges to a fixed point
        constexpr const auto force_tolerance = real{1e-9};
        // the refinement is initialized only when the unilateral active set
        // has settled: while the active set grows, the multipliers of the
        // internal solve do not reflect the newly activated rows (the solve
        // ran on the previous row layout), so the friction bound of a node
        // activated during this update is not yet meaningful. The number of
        // active rows at the last predictor update is the settlement check
        auto n_active_rows = 0;
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (this->active_rows[r]) {
            ++n_active_rows;
          }
        }
        const auto active_set_settled =
            static_cast<int>(n_active_rows) == this->predictor_active_row_count;
        this->predictor_active_row_count = static_cast<int>(n_active_rows);
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r]) {
            continue;
          }
          const int nr = this->exposed_normal_rows[r];
          if (nr < 0) {
            continue;
          }
          // the pending plastic slip starts from the committed plastic slip:
          // an elastic node keeps its history, a plastic node is updated by
          // the corrector below. The committed plastic slip is frozen during
          // the internal solves of the time step and the pending state is
          // committed once the active-set loop has stabilized
          this->row_pending_plastic_slip[r] = this->row_plastic_slip[r];
          // the normal force supporting the friction bound
          const auto lambda_N = multipliers[nr];
          // the total tangential slip at the solution, i.e. the tangential
          // component of the displacement with respect to the frozen contact
          // normal
          mfem::Vector u_node(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            u_node[d] = u[this->row_dofs[r][d]];
          }
          const auto& n_r = this->row_contact_normals[r];
          auto normal_disp = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            normal_disp += u_node[d] * n_r[d];
          }
          mfem::Vector s(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s[d] = u_node[d] - normal_disp * n_r[d];
          }
          // return mapping at the solution: the elastic slip is the total
          // slip minus the plastic slip, and the trial force is the stiffness
          // times the elastic slip
          mfem::Vector s_el(this->mesh_dimension);
          mfem::Vector f_trial(this->mesh_dimension);
          auto f_trial_norm = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s_el[d] = s[d] - this->row_plastic_slip[r][d];
            f_trial[d] = kt * s_el[d];
            f_trial_norm += f_trial[d] * f_trial[d];
          }
          f_trial_norm = std::sqrt(f_trial_norm);
          // the friction bound is clamped at zero, as in the force law of
          // addFrictionContribution: a node carried by a non positive normal
          // force carries no friction
          const auto bound = mu * std::max(lambda_N, real{0.0});
          // the friction force: the smooth cone of the elastic slip, consistent
          // with the force law of addFrictionContribution
          auto s_el_sq = 0.0;
          for (int d = 0; d != this->mesh_dimension; ++d) {
            s_el_sq += s_el[d] * s_el[d];
          }
          const auto eps = this->regularization;
          const auto denom = std::sqrt(s_el_sq + eps * eps);
          mfem::Vector f(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            f[d] = bound * s_el[d] / denom;
          }
          // detect the motion of the friction force across the updates
          auto max_diff = 0.0;
          auto max_abs = real{1.0};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            max_diff = std::max(
                max_diff, std::abs(f[d] - this->row_friction_forces[r][d]));
            max_abs = std::max(max_abs, std::abs(f[d]));
          }
          if (max_diff > force_tolerance * max_abs) {
            moved = true;
          }
          this->row_friction_forces[r] = f;
          // plastic corrector: the plastic slip absorbs the excess of the
          // trial force over the bound, so that the elastic slip and hence
          // the friction force are returned to the bound. It is skipped when
          // the bound is non-positive: a node with no contact pressure carries
          // no friction, and resetting its plastic slip at zero pressure would
          // erase its slip history
          if (bound > 0.0 && f_trial_norm > bound) {
            const auto scale = bound / (kt * f_trial_norm);
            for (int d = 0; d != this->mesh_dimension; ++d) {
              this->row_pending_plastic_slip[r][d] = s[d] - scale * f_trial[d];
            }
          }
        }
        if (!moved && active_set_settled) {
          // the predictor reached a fixed point, the friction force no
          // longer moves across the updates and the unilateral active set
          // has settled, hence the multipliers reflect the active rows: the
          // primal-dual active-set refinement takes over, initialized from
          // the state of the predictor. Every active node which is not
          // shared sticks, locked at its current tangential displacement:
          // the predictor moved the nodes freely, hence the locks written at
          // the activation of the contact are stale, and the Coulomb bound
          // test of the refinement decides the stick to slip transitions.
          // The refinement exposes the tangential rows of the sticking
          // nodes, hence the constraint data is rebuilt. The phase persists
          // across the time steps: the refinement of a step is warm started
          // from the state of the previous step, and the predictor does not
          // run again
          this->friction_resolution_phase = FrictionResolutionPhase::Refinement;
          for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
            if (!this->active_rows[r]) {
              continue;
            }
            this->sticking_rows[r] = !this->row_shared[r];
            this->row_at_rest[r] = 0;
            this->row_friction_forces[r] = 0.0;
            if (this->sticking_rows[r]) {
              mfem::Vector u_node(this->mesh_dimension);
              for (int d = 0; d != this->mesh_dimension; ++d) {
                u_node[d] = u[this->row_dofs[r][d]];
              }
              for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
                auto lock = real{};
                for (int d = 0; d != this->mesh_dimension; ++d) {
                  lock += this->row_tangents[r][k][d] * u_node[d];
                }
                this->row_stick_locks[r][k] = lock;
              }
            }
          }
          // the refinement exposes the tangential rows of the sticking
          // nodes: the exposed constraint data is rebuilt, so that the
          // enforcement of the next internal solve sees the refinement
          // layout
          this->rebuildExposedData();
          // the friction state was re-initialized by the switch: the
          // active-set loop iterates once more with the refinement rows,
          // which the rebuilt constraint data exposes
          changed = true;
          moved = true;
        }
        return true;
      }
      if (this->friction_method != "FrictionForce" &&
          this->friction_method != "FixedMultiplier" &&
          this->friction_method != "SemiSmoothNewton" &&
          this->friction_method != "PrimalDualActiveSet") {
        // the Regularized method differentiates the friction law directly
        // and has no friction state to update; the PrimalDualActiveSet
        // method reaches this point in its refinement phase only, the
        // predictor phase having returned above
        return true;
      }
      const auto mu = this->friction_coefficient;
      // relative tolerance on the variation of the lagged friction force: the
      // active-set loop iterates while the force moves, so that it converges
      // to a fixed point
      constexpr const auto force_tolerance = real{1e-6};
      // a slipping node is a re-stick candidate for the elastic predictor
      // trial when it has come to rest, i.e. its tangential slip increment
      // over the last update vanishes: a node that is still moving is fed
      // the kinetic friction force and is not probed. The tolerance separates
      // the solver noise of a node at rest from the slip of a moving node
      constexpr const auto rest_tolerance = real{1e-6};
      // candidate rows whose stick to slip transitioned during this update:
      // their slip vanishes at the transition, so they are not evaluated for
      // the rest state in this update
      std::vector<char> transitioned(this->active_rows.size(), 0);
      // stick to slip transition: the Coulomb bound is violated when the
      // norm of the tangential reaction, which sustains the stick, exceeds
      // the friction bound set by the normal force
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r] || !this->sticking_rows[r]) {
          continue;
        }
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          continue;
        }
        const auto n_tangents = this->row_tangents[r].size();
        auto lambda_t = mfem::Vector(n_tangents);
        auto norm = real{};
        for (std::size_t k = 0; k != n_tangents; ++k) {
          lambda_t[k] = multipliers[nr + 1 + k];
          norm += lambda_t[k] * lambda_t[k];
        }
        norm = std::sqrt(norm);
        // the friction bound is clamped at zero for the refinement phase of
        // the PrimalDualActiveSet method, as in its force law: a node carried
        // by a non positive normal force carries no friction and cannot
        // violate the bound
        const auto lambda_N = multipliers[nr];
        const auto bound = this->friction_method == "PrimalDualActiveSet"
                               ? mu * std::max(lambda_N, real{0.0})
                               : mu * lambda_N;
        if (norm > bound) {
          this->sticking_rows[r] = 0;
          this->row_at_rest[r] = 0;
          transitioned[r] = 1;
          changed = true;
          // the slip direction is not recorded here: the slip vanishes at
          // the transition, hence it is established from the slip of the
          // node at the next update, which prevents the friction force from
          // oscillating
        }
      }
      if (changed) {
        this->rebuildExposedData();
      }
      // refreshing the lagged friction force of the slipping nodes: it is
      // the friction bound mu*lambda_N applied along the slip direction,
      // refreshed from the slip of the node and the normal force supported
      // by it
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r] || this->sticking_rows[r]) {
          this->row_friction_forces[r] = 0.0;
          for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
            this->row_friction_targets[r][k] = 0.0;
          }
          continue;
        }
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          continue;
        }
        mfem::Vector u_node(this->mesh_dimension);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          u_node[d] = u[this->row_dofs[r][d]];
        }
        const auto& n = this->row_contact_normals[r];
        // the slip increment over the time step, measured with respect to
        // the predictor state: the friction direction follows the current
        // relative motion of the node, so that the saturated kinetic
        // friction always opposes it, even under reversal or unloading,
        // where the accumulated slip direction would make the friction push
        // the node along its motion
        mfem::Vector du_node(this->mesh_dimension);
        mfem::Vector u_ref_node(this->mesh_dimension);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          u_ref_node[d] = u_ref[this->row_dofs[r][d]];
          du_node[d] = u_node[d] - u_ref_node[d];
        }
        auto normal_disp = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          normal_disp += du_node[d] * n[d];
        }
        mfem::Vector s(this->mesh_dimension);
        auto s_sq = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          s[d] = du_node[d] - normal_disp * n[d];
          s_sq += s[d] * s[d];
        }
        if (!transitioned[r]) {
          // the node was already slipping before this update: it is at rest
          // when its slip increment vanishes, hence it is a re-stick
          // candidate for the elastic predictor trial, whereas a node that
          // is still moving is not probed
          this->row_at_rest[r] =
              s_sq <= rest_tolerance * rest_tolerance ? 1 : 0;
        }
        // a degenerate increment, as at the beginning of the time step where
        // the predictor state is close to the previous solution, keeps the
        // direction recorded at the previous update: the active-set loop
        // iterates until the direction stabilizes
        constexpr const auto slip_increment_tolerance = real{1e-12};
        if (s_sq > slip_increment_tolerance * slip_increment_tolerance) {
          // the direction is updated by an under-relaxed blend toward the
          // increment direction: the raw increment mixes the physical slip
          // with the transient of the solver itself, so using it directly
          // makes the direction flip from one active-set iteration to the
          // next and the friction force oscillate around the predictor
          // state; the blend contracts this period-2 oscillation, whose
          // damping factor is |1 - 2 theta| < 1 for theta in (0, 1), and
          // converges to the self-consistent direction
          constexpr const auto direction_relaxation = real{0.5};
          s_sq = std::sqrt(s_sq);
          auto blended_sq = real{};
          mfem::Vector blended(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            blended[d] =
                (1.0 - direction_relaxation) * this->row_slip_directions[r][d] +
                direction_relaxation * (s[d] / s_sq);
            blended_sq += blended[d] * blended[d];
          }
          if (blended_sq >
              slip_increment_tolerance * slip_increment_tolerance) {
            blended_sq = std::sqrt(blended_sq);
            for (int d = 0; d != this->mesh_dimension; ++d) {
              this->row_slip_directions[r][d] = blended[d] / blended_sq;
            }
          }
        }
        if (this->friction_method == "SemiSmoothNewton" ||
            this->friction_method == "PrimalDualActiveSet") {
          // the saturated friction force is collected and compared across
          // the updates, as for the FrictionForce method: although the
          // resolution recomputes it from the normal multiplier, its
          // variation measures the motion of the friction state, which the
          // active set loop iterates until it vanishes. A slipping node
          // never sticks again within a resolution. For the refinement phase
          // of the PrimalDualActiveSet method the bound is clamped at zero,
          // as in its force law
          const auto lambda_N = multipliers[nr];
          const auto bound = this->friction_method == "PrimalDualActiveSet"
                                 ? mu * std::max(lambda_N, real{0.0})
                                 : mu * lambda_N;
          auto new_force = mfem::Vector(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            new_force[d] = bound * this->row_slip_directions[r][d];
          }
          auto max_diff = real{};
          auto max_abs = real{1.0};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            max_diff = std::max(
                max_diff,
                std::abs(new_force[d] - this->row_friction_forces[r][d]));
            max_abs = std::max(max_abs, std::abs(new_force[d]));
          }
          if (max_diff > force_tolerance * max_abs) {
            moved = true;
          }
          this->row_friction_forces[r] = new_force;
          continue;
        }
        if (this->friction_method == "FrictionForce") {
          // the lagged saturated friction force applied to the node
          auto new_force = mfem::Vector(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            new_force[d] =
                mu * multipliers[nr] * this->row_slip_directions[r][d];
          }
          auto max_diff = real{};
          auto max_abs = real{1.0};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            max_diff = std::max(
                max_diff,
                std::abs(new_force[d] - this->row_friction_forces[r][d]));
            max_abs = std::max(max_abs, std::abs(new_force[d]));
          }
          if (max_diff > force_tolerance * max_abs) {
            moved = true;
          }
          this->row_friction_forces[r] = new_force;
          continue;
        }
        // FixedMultiplier: the saturated friction traction is prescribed
        // through the multiplier of the tangential rows: the prescribed
        // multiplier conjugate to the equilibrated tangential row is the
        // boundary element scale times the traction component along the
        // tangent
        const auto scale = this->row_scales[r];
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          auto traction = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            traction +=
                this->row_tangents[r][k][d] * this->row_slip_directions[r][d];
          }
          const auto new_target = scale * (-mu * multipliers[nr] * traction);
          if (std::abs(new_target - this->row_friction_targets[r][k]) >
              force_tolerance * std::max(real{1.0}, std::abs(new_target))) {
            moved = true;
          }
          this->row_friction_targets[r][k] = new_target;
        }
      }
      if (this->friction_method == "PrimalDualActiveSet") {
        // rest criterion of the refinement phase: a node is a re-stick
        // candidate when its displacement is stable across the last update,
        // i.e. when it has reached the fixed point of the active-set
        // iteration. Unlike the slip increment over the time step, which
        // does not vanish for a node which moved during the step and settled
        // since, the displacement increment across the updates measures the
        // residual motion of the iteration: it vanishes at the fixed point
        // and is therefore independent of the time step count. Nodes which
        // transitioned during this update are excluded: their displacement
        // jumps at the transition
        constexpr const auto displacement_tolerance = real{1e-8};
        for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
          if (!this->active_rows[r]) {
            continue;
          }
          mfem::Vector u_node(this->mesh_dimension);
          for (int d = 0; d != this->mesh_dimension; ++d) {
            u_node[d] = u[this->row_dofs[r][d]];
          }
          auto delta_sq = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            const auto delta =
                u_node[d] - this->row_previous_displacements[r][d];
            delta_sq += delta * delta;
          }
          if (!transitioned[r]) {
            const auto at_rest =
                delta_sq <= displacement_tolerance * displacement_tolerance;
            this->row_at_rest[r] = at_rest ? 1 : 0;
          }
          this->row_previous_displacements[r] = u_node;
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateFrictionState

  bool RigidBodyUnilateralContact::prepareFrictionTrial(
      Context& ctx, const mfem::Vector& u_ref, bool& probed) noexcept {
    try {
      probed = false;
      this->trial_is_prepared = false;
      this->trial_rows.clear();
      const auto probes_re_stick =
          (this->friction_method == "SemiSmoothNewton" &&
           this->friction_tangential_multiplier == "Eliminated") ||
          (this->friction_method == "PrimalDualActiveSet" &&
           this->friction_resolution_phase ==
               FrictionResolutionPhase::Refinement);
      if (!this->hasFriction() || !probes_re_stick ||
          this->getStrategy() != Strategy::LagrangeMultipliers) {
        // the re-stick trial is resolved for the SemiSmoothNewton method
        // with the Eliminated treatment of the tangential multipliers and
        // for the refinement phase of the PrimalDualActiveSet method, both
        // enforced by Lagrange multipliers: the trial solve carries the tie
        // reaction of each probed node as the multiplier of its tangential
        // row, which the friction bound is compared to. The other resolution
        // methods keep their current state: the Prescribed treatment replaces
        // the tangential rows of the slipping nodes by Dirichlet rows on the
        // multiplier increments, hence the trial reaction is not recoverable
        // from the trial solve, and the Elimination strategy recovers the
        // friction bound from the multiplier estimate, which the trial does
        // not refresh. The predictor phase of the PrimalDualActiveSet method
        // exposes no tangential row: it is resolved by the return mapping
        return true;
      }
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r] || this->sticking_rows[r] ||
            this->row_shared[r] || !this->row_at_rest[r] ||
            this->row_restick_probed[r]) {
          // only the active slipping nodes that have come to rest and whose
          // tangential degree of freedom is not prescribed by another
          // constraint are probed: a node that is still moving is fed the
          // kinetic friction force, the re-stick of a shared node would make
          // the constraint blocks share degrees of freedom, which the coupled
          // system does not support, and a node already probed during this
          // time step is not probed again, see resetFrictionReStickProbes
          continue;
        }
        if (this->row_tangents[r].empty()) {
          continue;
        }
        this->row_restick_probed[r] = 1;
        this->trial_rows.push_back(r);
        // the node is tied at the reference state passed by the solver: its
        // tangential displacement is locked at the value it has at that
        // state -- the beginning of the time step for the per-step trial,
        // the current state for the probe run within the active-set loop --
        // as for a node entering the active set
        this->sticking_rows[r] = 1;
        mfem::Vector u_node(this->mesh_dimension);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          u_node[d] = u_ref[this->row_dofs[r][d]];
        }
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          auto lock = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            lock += this->row_tangents[r][k][d] * u_node[d];
          }
          this->row_stick_locks[r][k] = lock;
        }
      }
      if (this->trial_rows.empty()) {
        // no slipping node to probe: the resolution keeps its current state
        return true;
      }
      this->rebuildExposedData();
      this->trial_is_prepared = true;
      probed = true;
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of prepareFrictionTrial

  bool RigidBodyUnilateralContact::resolveFrictionTrial(
      Context& ctx, const mfem::Vector& multipliers, bool& changed) noexcept {
    try {
      changed = false;
      if (!this->trial_is_prepared) {
        return true;
      }
      for (const auto r : this->trial_rows) {
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          // the normal row of the node is not exposed: the friction bound
          // cannot be evaluated, hence the node keeps slipping
          this->sticking_rows[r] = 0;
          continue;
        }
        // the tie reaction required to hold the node at the reference state,
        // recovered from the trial solve: it is the friction the node would
        // carry if it stuck again
        const auto n_tangents = this->row_tangents[r].size();
        auto norm = real{};
        for (std::size_t k = 0; k != n_tangents; ++k) {
          const auto lambda_t = multipliers[nr + 1 + k];
          norm += lambda_t * lambda_t;
        }
        norm = std::sqrt(norm);
        // the friction bound is clamped at zero for the refinement phase of
        // the PrimalDualActiveSet method, as in its force law: a node carried
        // by a non positive normal force in the trial carries no friction and
        // keeps slipping
        const auto bound = this->friction_method == "PrimalDualActiveSet"
                               ? this->friction_coefficient *
                                     std::max(multipliers[nr], real{0.0})
                               : this->friction_coefficient * multipliers[nr];
        if (norm > bound) {
          // the tie reaction exceeds the friction bound set by the normal
          // force supported by the node in the trial: the node keeps
          // slipping
          this->sticking_rows[r] = 0;
        } else {
          // the tie reaction falls within the friction bound: the node is
          // statically admissible at the reference state, hence it sticks
          // again, locked at the reference state
          changed = true;
        }
      }
      this->rebuildExposedData();
      this->trial_is_prepared = false;
      this->trial_rows.clear();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of resolveFrictionTrial

  bool RigidBodyUnilateralContact::abortFrictionTrial(Context& ctx) noexcept {
    try {
      if (!this->trial_is_prepared) {
        return true;
      }
      // the probed nodes were slipping before the trial: they keep slipping
      // and the exposed constraint data is restored
      for (const auto r : this->trial_rows) {
        this->sticking_rows[r] = 0;
      }
      this->rebuildExposedData();
      this->trial_is_prepared = false;
      this->trial_rows.clear();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of abortFrictionTrial

  bool RigidBodyUnilateralContact::resetFrictionReStickProbes(
      Context& ctx) noexcept {
    try {
      // the ratchet is reset at the beginning of the time step: every
      // slipping node which has come to rest is probed again, the trial being
      // run at most once per node per time step
      std::fill(this->row_restick_probed.begin(),
                this->row_restick_probed.end(), 0);
      // the outer iteration counter and the fixed-point acceleration history
      // are reset at the beginning of the time step: the outer iteration of
      // the AugmentedLagrangian method is restarted from the warm started
      // reaction
      this->al_outer_iteration = 0;
      if (this->acceleration) {
        this->acceleration->reset();
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of resetFrictionReStickProbes

  bool RigidBodyUnilateralContact::commitFrictionPlasticState(
      Context& ctx) noexcept {
    try {
      if (this->friction_method != "PrimalDualActiveSet") {
        return true;
      }
      // the plastic slip frozen during the internal solves of the time step is
      // replaced by the pending plastic slip computed by the last update of
      // the friction state, so that the next time step starts from a plastic
      // state consistent with the solution of this time step
      for (std::size_t r = 0; r != this->row_plastic_slip.size(); ++r) {
        this->row_plastic_slip[r] = this->row_pending_plastic_slip[r];
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of commitFrictionPlasticState

  bool RigidBodyUnilateralContact::getPrescribedMultipliers(
      Context& ctx,
      const mfem::Vector& multipliers,
      mfem::Array<int>& rows,
      mfem::Vector& targets) noexcept {
    try {
      rows.DeleteAll();
      targets.SetSize(0);
      if (this->friction_method != "FixedMultiplier" &&
          !this->prescribesSlipMultipliers()) {
        return true;
      }
      const auto mu = this->friction_coefficient;
      auto values = std::vector<real>{};
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        // only the nodes carrying exposed tangential rows in the slip state
        // have a prescribed multiplier: the shared nodes carry no tangential
        // row and the sticking nodes keep their tangential row as an equality
        if (!this->exposesTangentialRows(r) || this->sticking_rows[r]) {
          continue;
        }
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          continue;
        }
        // the prescribed multiplier conjugate to the equilibrated tangential
        // row is the boundary element scale times the saturated traction
        // component along the tangent: the saturated friction traction is
        // the friction bound mu*lambda_N applied against the slip direction
        const auto scale = this->row_scales[r];
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          auto traction = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            traction +=
                this->row_tangents[r][k][d] * this->row_slip_directions[r][d];
          }
          rows.Append(nr + static_cast<int>(k) + 1);
          values.push_back(scale * (-mu * multipliers[nr] * traction));
        }
      }
      targets.SetSize(values.size());
      for (std::size_t i = 0; i != values.size(); ++i) {
        targets[i] = values[i];
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of getPrescribedMultipliers

  const mfem::SparseMatrix& RigidBodyUnilateralContact::getConstraintMatrix()
      const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& RigidBodyUnilateralContact::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& RigidBodyUnilateralContact::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  bool RigidBodyUnilateralContact::isUnilateral() const noexcept {
    return true;
  }  // end of isUnilateral

  const mfem::SparseMatrix*
  RigidBodyUnilateralContact::getCandidateConstraintMatrix() const noexcept {
    return this->candidate_matrix.get();
  }  // end of getCandidateConstraintMatrix

  void RigidBodyUnilateralContact::getContactDofs(
      mfem::Array<int>& dofs) const noexcept {
    // only the AugmentedLagrangian friction resolution method exposes no row:
    // it applies the contact reaction as an external load on all the candidate
    // rows, hence the degrees of freedom of the candidate rows are the degrees
    // of freedom on which the constraint acts beyond its (empty) exposed rows.
    // The other friction resolution methods (and the frictionless contact)
    // expose the rows carrying their contribution: they fill nothing
    if (this->hasFriction() && this->friction_method == "AugmentedLagrangian") {
      dofs.Reserve(dofs.Size() + static_cast<int>(this->row_dofs.size()) *
                                     this->mesh_dimension);
      for (const auto& dofs_of_row : this->row_dofs) {
        for (const auto dof : dofs_of_row) {
          dofs.Append(dof);
        }
      }
    }
  }  // end of getContactDofs

  RigidBodyUnilateralContact::~RigidBodyUnilateralContact() = default;

}  // end of namespace mfem_mgis