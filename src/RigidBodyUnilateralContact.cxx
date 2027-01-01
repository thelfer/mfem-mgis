/*!
 * \file   src/RigidBodyUnilateralContact.cxx
 * \brief  This file implements the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/fe.hpp>
#include <mfem/fem/eltrans.hpp>
#include <mfem/fem/intrules.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mfem/linalg/hypre.hpp>
#include <mpi.h>
#ifdef MFEM_USE_MUMPS
#include <mfem/linalg/mumps.hpp>
#endif
#endif /* MFEM_USE_MPI */
#include <TFEL/Math/General/IEEE754.hxx>
#include <TFEL/Math/tvector.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#ifdef MFEM_USE_MPI
#include <mfem/mesh/pmesh.hpp>
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief tolerance on the gap `n_r,i . u_i - g_i(t)` used to decide
     * whether a node of the contacted boundary belongs to the active set
     */
    constexpr const auto gap_tolerance = real{1e-10};
    // change of the unit contact normal below which it is considered settled
    constexpr const auto normal_tolerance = real{1e-8};

    /*!
     * \brief tolerance under which the distance of the nodes of the active
     * set to the rigid body outer surface is accepted once it no longer
     * decreases: it is then a round-off error, e.g. if the radius of the body
     * is large compared to the displacements. The first one is relative to the
     * largest displacement, the second one to the coordinates of the nodes: the
     * displacements may be of the order of the round-off errors, e.g. if the
     * body only touches the boundary
     */
    constexpr const auto stagnation_tolerance = real{1e-6};
    constexpr const auto stagnation_position_tolerance = real{1e-9};
    /*!
     * \brief absolute threshold under which a vector component is discarded
     * when the normal or the tangential direction of a candidate row is
     * built: the threshold is absolute, whereas `buildNormalConstraints`
     * normalizes the direction relatively
     */
    constexpr const auto discarded_component_tolerance = real{1e-10};
    /*!
     * \brief round-off amplification of the contact activation tolerance:
     * the gap tolerance is the largest of a term relative to the
     * displacement and this absolute round-off term
     */
    constexpr const auto contact_roundoff_amplification = real{100};
    /*!
     * \brief upper bound of the `InteriorPointMargin` parameter: the margin
     * of the interior point balls is a small fraction of the contact plane
     */
    constexpr const auto interior_point_margin_max = real{1e-3};
    /*!
     * \brief multiple of the characteristic length of the contacted boundary
     * giving the clearance cutoff of the interior point resolution: a
     * candidate node farther than ten times the largest boundary edge from
     * the rigid body outer surface cannot participate in the contact during
     * the incremental step and is withheld from the second-order cone
     * complementarity problem, see `resolveInteriorPointContact` and the
     * clearance cutoff member
     */
    constexpr const auto clearance_cutoff_factor = real{10};

    /*!
     * \brief characteristic length of the contacted boundary: the largest
     * distance between two vertices of the boundary elements of the
     * contacted boundary attributes (an upper bound of their edge lengths).
     * In parallel computations, it is the largest value over the processes
     * \param[in] fed: finite element discretization
     * \param[in] atts: contacted boundary attributes
     * \return the characteristic length, zero if no boundary element was
     * found
     */
    template <bool parallel>
    real computeContactBoundaryCharacteristicLength(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      auto characteristic_length = real{};
      for (int b = 0; b != mesh.GetNBE(); ++b) {
        const auto attribute = mesh.GetBdrAttribute(b);
        auto contacted = false;
        for (const auto att : atts) {
          if (attribute == static_cast<int>(att)) {
            contacted = true;
            break;
          }
        }
        if (!contacted) {
          continue;
        }
        const auto* const element = mesh.GetBdrElement(b);
        mfem::Array<int> vertices;
        element->GetVertices(vertices);
        for (int i = 0; i != vertices.Size(); ++i) {
          for (int j = i + 1; j != vertices.Size(); ++j) {
            const auto* const p1 = mesh.GetVertex(vertices[i]);
            const auto* const p2 = mesh.GetVertex(vertices[j]);
            auto squared_distance = real{};
            for (int k = 0; k != mesh.SpaceDimension(); ++k) {
              const auto d = p1[k] - p2[k];
              squared_distance += d * d;
            }
            characteristic_length = std::max(
                characteristic_length, std::sqrt(squared_distance));
          }
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &characteristic_length, 1,
                      mfem_mgis::mpi_type<real>, MPI_MAX, mesh.GetComm());
      }
#endif /* MFEM_USE_MPI */
      return characteristic_length;
    }  // end of computeContactBoundaryCharacteristicLength

    /*!
     * \brief clearance cutoff of the interior point resolution: ten times
     * the characteristic length of the contacted boundary, infinite when the
     * characteristic length cannot be computed (no cutoff)
     */
    real computeClearanceCutoff(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts) {
      auto characteristic_length = real{};
      if (!fed.describesAParallelComputation()) {
        characteristic_length =
            computeContactBoundaryCharacteristicLength<false>(fed, atts);
      } else {
#ifdef MFEM_USE_MPI
        characteristic_length =
            computeContactBoundaryCharacteristicLength<true>(fed, atts);
#endif /* MFEM_USE_MPI */
      }
      if ((characteristic_length > real{}) &&
          std::isfinite(characteristic_length)) {
        return clearance_cutoff_factor * characteristic_length;
      }
      return std::numeric_limits<real>::infinity();
    }  // end of computeClearanceCutoff

    /*!
     * \brief orthonormal tangent basis of the contact plane: t1 (and t2 in
     * three dimensions) span the plane orthogonal to the unit contact normal
     * n_r. t1 is the normalized cross product of n_r with the coordinate axis
     * whose component of n_r is smallest in magnitude, hence non-degenerate
     * and deterministic; t2 = n_r x t1. R5.03.52 derives the basis from the
     * master surface parametrization, which the rigid body outer surface does
     * not provide: the basis choice is ours and the physics does not depend
     * on it, the tangent plane being the same
     */
    void computeTangentBasis(const mfem::Vector& n_r,
                             const int dim,
                             mfem::Vector& t1,
                             mfem::Vector& t2) {
      t1.SetSize(dim);
      t2.SetSize(dim);
      if (dim == 2) {
        t1[0] = -n_r[1];
        t1[1] = n_r[0];
        return;
      }
      auto m = 0;
      auto smallest = std::abs(n_r[0]);
      for (int k = 1; k != 3; ++k) {
        if (std::abs(n_r[k]) < smallest) {
          smallest = std::abs(n_r[k]);
          m = k;
        }
      }
      // t1 = normalize(e_m x n_r)
      mfem::Vector e(dim);
      e = 0.0;
      e[m] = 1.0;
      t1[0] = e[1] * n_r[2] - e[2] * n_r[1];
      t1[1] = e[2] * n_r[0] - e[0] * n_r[2];
      t1[2] = e[0] * n_r[1] - e[1] * n_r[0];
      const auto n1 = t1.Norml2();
      if (n1 > real{}) {
        t1 *= 1.0 / n1;
      }
      // t2 = n_r x t1
      t2[0] = n_r[1] * t1[2] - n_r[2] * t1[1];
      t2[1] = n_r[2] * t1[0] - n_r[0] * t1[2];
      t2[2] = n_r[0] * t1[1] - n_r[1] * t1[0];
    }

    template <bool parallel>
    void checkBoundaryAttributes(attributes::MayThrow,
                                 const FiniteElementDiscretization& fed,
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
        attributes::MayThrow, const FiniteElementDiscretization& fed) {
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

    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraintsDispatch(
        attributes::MayThrow may_throw,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        mfem::Array<int>& row_starts) {
      if (atts.empty()) {
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: at least one "
            "boundary attribute is required");
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkNormalDisplacementDimensions<true>(may_throw, fed);
        checkBoundaryAttributes<true>(may_throw, fed, atts);
        return buildNormalConstraints<true>(fed.getFiniteElementSpace<true>(),
                                            atts, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkNormalDisplacementDimensions<false>(may_throw, fed);
      checkBoundaryAttributes<false>(may_throw, fed, atts);
      return buildNormalConstraints<false>(fed.getFiniteElementSpace<false>(),
                                           atts, row_starts);
    }  // end of buildNormalConstraintsDispatch

    /*!
     * \brief collect the degrees of freedom and the reference position of
     * some nodes
     * \param[in] fed: finite element discretization
     * \param[in] node_dofs: one of the true degrees of freedom of each node
     * \param[out] dofs: true degrees of freedom of each node, ordered by
     * component
     * \param[out] coordinates: reference position of each node
     */
    template <bool parallel>
    void collectNodeData(const FiniteElementDiscretization& fed,
                         const std::vector<int>& node_dofs,
                         std::vector<std::vector<int>>& dofs,
                         std::vector<mfem::Vector>& coordinates) {
      // the finite element space is not modified, hence the const_cast
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          fed.getFiniteElementSpace<parallel>());
      const auto dim = fed.getMesh<parallel>().Dimension();
      // returns a negative number if the process does not own the node
      const auto get_true_dof = [&fespace](const int dof, const int d) {
        const auto vdof = fespace.DofToVDof(dof, d);
        if constexpr (parallel) {
          return fespace.GetLocalTDofNumber(vdof);
        } else {
          return vdof;
        }
      };
      std::map<int, int> nodes;
      for (int dof = 0; dof != fespace.GetNDofs(); ++dof) {
        for (int d = 0; d != dim; ++d) {
          if (const auto tdof = get_true_dof(dof, d); tdof >= 0) {
            nodes[tdof] = dof;
          }
        }
      }
      dofs.reserve(node_dofs.size());
      for (const auto tdof : node_dofs) {
        auto& node = dofs.emplace_back();
        for (int d = 0; d != dim; ++d) {
          node.push_back(get_true_dof(nodes.at(tdof), d));
        }
      }
      coordinates.assign(node_dofs.size(), mfem::Vector(dim));
      for (int d = 0; d != dim; ++d) {
        // all the degrees of freedom of a node are equal to its coordinate `d`
        auto coordinate = mfem::VectorFunctionCoefficient(
            dim, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
        auto f = GridFunction<parallel>(&fespace);
        f.ProjectCoefficient(coordinate);
        auto values = mfem::Vector{};
        f.GetTrueDofs(values);
        for (std::size_t i = 0; i != node_dofs.size(); ++i) {
          coordinates[i][d] = values[node_dofs[i]];
        }
      }
    }  // end of collectNodeData

    void collectNodeDataDispatch(const FiniteElementDiscretization& fed,
                                 const std::vector<int>& node_dofs,
                                 std::vector<std::vector<int>>& dofs,
                                 std::vector<mfem::Vector>& coordinates) {
#ifdef MFEM_USE_MPI
      if (fed.describesAParallelComputation()) {
        collectNodeData<true>(fed, node_dofs, dofs, coordinates);
        return;
      }
#endif /* MFEM_USE_MPI */
      collectNodeData<false>(fed, node_dofs, dofs, coordinates);
    }  // end of collectNodeDataDispatch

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
     *   `buildNormalConstraints` at the parametric center of the element,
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
        // element, computed as in `buildNormalConstraints`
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
        attributes::MayThrow,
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
      if (contains(params, "Boundary") && contains(params, "Boundaries")) {
        raise(
            "RigidBodyUnilateralContact: both Boundary and Boundaries "
            "parameters specified");
      }
      if (!contains(params, "Boundary") && !contains(params, "Boundaries")) {
        raise(
            "RigidBodyUnilateralContact: no parameter named Boundary nor "
            "Boundaries given");
      }
      const auto& p = contains(params, "Boundary")
                          ? get(may_throw, params, "Boundary")
                          : get(may_throw, params, "Boundaries");
      return getBoundariesIdentifiers(may_throw, fed, p);
    }  // end of getBoundaryIdentifiers

    /*!
     * \brief build the rigid body described by the Body parameter of the
     * constraint
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint
     * \return the rigid body
     * \throws std::runtime_error if the Body parameter is missing, if it is
     * neither a dictionary nor a string, if the rigid body cannot be built
     * by the RigidBodyFactory or if it cannot be found in the mesh
     * discretization
     */
    RigidBodyHandle getRigidBodyHandle(attributes::Throwing may_throw,
                                       Context& ctx,
                                       const FiniteElementDiscretization& fed,
                                       const Parameters& params) {
      auto or_raise = ctx.getThrowingFailureHandler();
      if (!contains(params, "Body")) {
        raise("RigidBodyUnilateralContact: no parameter named Body given");
      }
      const auto& p = get(may_throw, params, "Body");
      if (is<Parameters>(p)) {
        // the body is described by a factory argument: the unique key is the
        // name of a rigid body registered in the RigidBodyFactory and the
        // value is the dictionary of the parameters of this rigid body
        const auto ofa =
            extractFactoryArgument(may_throw, get<Parameters>(may_throw, p));
        return RigidBodyFactory::get().generate(ctx, ofa.first, ofa.second) |
               or_raise;
      }
      if (is<std::string>(p)) {
        // the body is the name of a rigid body registered in the mesh
        // discretization with MeshDiscretization::addRigidBody
        const auto& n = get<std::string>(may_throw, p);
        return fed.getRigidBody(ctx, n) | or_raise;
      }
      raise(
          "RigidBodyUnilateralContact: the Body parameter must be a "
          "dictionary or a string");
    }  // end of getRigidBodyHandle

  }  // end of anonymous namespace

  RigidBodyUnilateralContact::RigidBodyUnilateralContact(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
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
        rigid_body{},
        motion_version{},
        orient_normals{},
        small_strain{},
        current_time{},
        constraint_matrix{},
        row_starts{},
        constraint_rhs{},
        gap_work{} {
    // NOTE: members are initialized in declaration order
    // the rows built by buildNormalConstraints provide the scale factor
    // and the outward normal of each node
    auto blocks = mfem::Array<int>{};
    const auto boundary_normals = buildNormalConstraintsDispatch(
        may_throw, fed, this->boundary_attributes, blocks);
    this->mesh_dimension = getSpaceDimension(fed);
    this->true_vsize = boundary_normals->Width();
#ifdef MFEM_USE_MPI
    if (fed.describesAParallelComputation()) {
      this->comm = fed.getFiniteElementSpace<true>().GetComm();
    }
#endif /* MFEM_USE_MPI */
    // the orientation of the rigid body normal presumes that the boundary
    // normals are oriented outward, which presupposes that the contacted
    // boundary is a true boundary
    checkTrueOutwardBoundariesDispatch(may_throw, fed,
                                       this->boundary_attributes);
    // each block of rows is associated with a node
    auto node_dofs = std::vector<int>{};
    node_dofs.reserve(blocks.Size());
    for (int k = 0; k + 1 < blocks.Size(); ++k) {
      if (blocks[k] != blocks[k + 1]) {
        node_dofs.push_back(boundary_normals->GetRowColumns(blocks[k])[0]);
      }
    }
    collectNodeDataDispatch(fed, node_dofs, this->row_dofs,
                            this->row_coordinates);
    // there is a single candidate row per node, as the normal of the rigid
    // body is unique. The normals of a node which belongs to several
    // boundaries are summed
    auto is_degenerate = false;
    this->row_scales.reserve(blocks.Size());
    this->row_boundary_normals.reserve(blocks.Size());
    for (int k = 0; k + 1 < blocks.Size(); ++k) {
      if (blocks[k] == blocks[k + 1]) {
        continue;
      }
      const auto& dofs = this->row_dofs[this->row_scales.size()];
      auto n_b = mfem::Vector(this->mesh_dimension);
      n_b = 0.0;
      for (int r = blocks[k]; r != blocks[k + 1]; ++r) {
        for (int j = 0; j != boundary_normals->RowSize(r); ++j) {
          const auto p = std::find(dofs.begin(), dofs.end(),
                                   boundary_normals->GetRowColumns(r)[j]);
          n_b[static_cast<int>(p - dofs.begin())] +=
              boundary_normals->GetRowEntries(r)[j];
        }
      }
      const auto scale = static_cast<real>(n_b.Norml2());
      if (tfel::math::ieee754::fpclassify(scale) == FP_ZERO) {
        is_degenerate = true;
        break;
      }
      n_b /= scale;
      this->row_scales.push_back(scale);
      this->row_boundary_normals.push_back(n_b);
    }
#ifdef MFEM_USE_MPI
    // the exception must be thrown by all the processes, else the computation
    // would be desynchronized
    if (this->comm != MPI_COMM_NULL) {
      is_degenerate = isTrueOnAnyProcess(this->comm, is_degenerate);
    }
#endif /* MFEM_USE_MPI */
    if (is_degenerate) {
      raise(
          "RigidBodyUnilateralContact::"
          "RigidBodyUnilateralContact: degenerate boundary "
          "element");
    }
    // the candidate matrix is empty until the rigid body is defined with
    // `defineRigidBody` or `defineRigidBodyOuterSurface`
    this->candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(0, this->true_vsize);
    this->row_starts.Append(0);
    // the clearance cutoff of the interior point resolution: ten times the
    // characteristic length of the contacted boundary, see the helper
    this->clearance_cutoff =
        computeClearanceCutoff(fed, this->boundary_attributes);
    // the mortar contact elements are built here, from the reference
    // geometry: they are used by the mortar discretization selected with
    // `setDiscretization`, see issue #553. They are built in sequential and
    // in parallel computations, the builder dispatching on the type of the
    // computation, and the node-to-segment discretization does not use them
    this->buildMortarContactElements(fed, this->boundary_attributes);
  }  // end of
     // RigidBodyUnilateralContact::RigidBodyUnilateralContact

  RigidBodyUnilateralContact::RigidBodyUnilateralContact(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const Parameters& params)
      : RigidBodyUnilateralContact(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    // NOTE: members are initialized in declaration order
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<Parameters, std::string>(
                "Body",
                "the rigid body on which the contact is prescribed, either a "
                "factory argument or the name of a rigid body registered in "
                "the mesh discretization",
                {.required = true})
            .add<size_type, std::string>(
                "Boundary", "identifier or name of the contacted boundary")
            .add<size_type, std::string, std::vector<Parameter>>(
                "Boundaries",
                "identifiers or names of the contacted boundaries")
            .add<bool>("SmallStrainHypothesis",
                       "measure the gap at the reference position of the "
                       "boundary nodes")
            .add<Parameters, std::string>(
                "Strategy",
                "enforcement strategy, either a string ('Elimination' or "
                "'LagrangeMultipliers') or a dictionary whose single key is "
                "the name of the strategy and whose value is a dictionary of "
                "the method parameters of the strategy")
            .add<Parameters, std::string>(
                "FrictionModel",
                "friction model, a dictionary whose single key is the name of "
                "the model ('Coulomb') and whose value is a dictionary of the "
                "parameters of the model")
            .add<std::string>(
                "Discretization",
                "contact discretization, 'NodeToSegment' by default or "
                "'Mortar', see setDiscretization and issue #553");
    validator.validate(ctx, params) | or_raise;
    // the contact discretization is selected by the optional Discretization
    // parameter. The mortar discretization is restricted in parallel
    // computations to the finite strain hypothesis, and the rows whose
    // columns span several processes are supported only by the Lagrange
    // multiplier strategy: these restrictions are checked when the candidate
    // rows are built and when the enforcement is built, see
    // buildCandidateRowsMortar, ConstraintEnforcement::build and issues
    // #553 and #641
    if (contains(params, "Discretization")) {
      const auto& discretization =
          get<std::string>(may_throw, params, "Discretization");
      this->setDiscretization(discretization);
    }
    this->setStrategySpecifications(
        extractStrategySpecifications(may_throw, params));
    // the friction model is selected by the FrictionModel parameter, whose
    // value is a dictionary with a single entry, the name of the friction
    // model, associated with a dictionary of the parameters of the model
    if (contains(params, "FrictionModel")) {
      this->parseFrictionModel(
          may_throw, get<Parameters>(may_throw, params, "FrictionModel"));
    }
    // the rigid body is built from the Body parameter, either by the
    // RigidBodyFactory or retrieved from the mesh discretization
    auto handle = getRigidBodyHandle(may_throw, ctx, fed, params);
    if (contains(params, "SmallStrainHypothesis")) {
      this->setSmallStrainHypothesis(
          get<bool>(may_throw, params, "SmallStrainHypothesis"));
    }
    this->defineRigidBody(ctx, std::move(handle)) | or_raise;
  }  // end of
     // RigidBodyUnilateralContact::RigidBodyUnilateralContact

  void RigidBodyUnilateralContact::parseFrictionModel(
      attributes::Throwing throwing, const Parameters& fm) {
    // the FrictionModel parameter is a dictionary with a single entry, the
    // name of the friction model, associated with a dictionary of the
    // parameters of the model, as extracted by extractFactoryArgument. The
    // members are committed on success only, so that a failure leaves the
    // constraint unchanged, as in setRigidBody
    const auto [model, model_parameters] = extractFactoryArgument(throwing, fm);
    if (model != "Coulomb") {
      raise("invalid friction model '" + model + "': expected 'Coulomb'");
    }
    // the friction resolution method is selected by the optional Method
    // parameter of the model dictionary, AugmentedLagrangian by default
    auto method = std::string{"AugmentedLagrangian"};
    auto coefficient = real{};
    auto friction_acceleration = std::string{"UAnderson"};
    auto uzawa_tolerance = RigidBodyUnilateralContact::default_uzawa_tolerance;
    auto coefficient_found = false;
    auto acceleration_found = false;
    auto anderson_found = false;
    auto acceleration_params_found = false;
    auto uzawa_tolerance_found = false;
    auto ipm_params_found = false;
    // the schedule parameters of the interior point resolution of the
    // Coulomb friction law, see InteriorPointFriction::Parameters
    InteriorPointFriction::Parameters ipm_parameters;
    for (const auto& [name, value] : model_parameters) {
      if (name == "Method") {
        if (!is<std::string>(value)) {
          raise("the Method parameter of the friction model '" + model +
                "' must be a string");
        }
        method = get<std::string>(throwing, model_parameters, "Method");
        if ((method != "AugmentedLagrangian") && (method != "InteriorPoint") &&
            (method != "InteriorPointContact")) {
          raise("invalid friction method '" + method +
                "': expected 'AugmentedLagrangian', 'InteriorPoint' or "
                "'InteriorPointContact'");
        }
      } else if (name == "FrictionCoefficient") {
        if (!is<real>(value)) {
          raise("the FrictionCoefficient parameter must be a real");
        }
        coefficient =
            get<real>(throwing, model_parameters, "FrictionCoefficient");
        if ((!std::isfinite(coefficient)) || (coefficient <= 0.0)) {
          raise(
              "the FrictionCoefficient parameter must be strictly positive");
        }
        coefficient_found = true;
      } else if (name == "Acceleration") {
        // the fixed-point acceleration of the outer Uzawa iteration resolving
        // the lagged semi-multipliers: UAnderson by default, None disables it
        if (!is<std::string>(value)) {
          raise("the Acceleration parameter of the friction model '" + model +
                "' must be a string");
        }
        friction_acceleration =
            get<std::string>(throwing, model_parameters, "Acceleration");
        // the valid acceleration algorithms: the factory returns a null
        // pointer for any other value, i.e. no acceleration
        static const std::vector<std::string> valid_accelerations{
            "None",
            "CrossSecant",
            "UAnderson",
            "Steffensen",
            "Secant",
            "AlternateSecant",
            "Alternate2Delta",
            "AlternateDelta2",
            "CrossedDelta2",
            "Crossed2Delta",
            "IronsTuck",
            "Castem"};
        if (std::find(valid_accelerations.begin(), valid_accelerations.end(),
                      friction_acceleration) == valid_accelerations.end()) {
          raise("invalid Acceleration parameter '" + friction_acceleration +
                "': expected 'None' or one of the acceleration algorithms");
        }
        acceleration_found = true;
      } else if (name == "AndersonMethodOrder" ||
                 name == "AndersonAlternance") {
        // the Anderson method order (the number of stored iterates combined)
        // and the alternance order (the mixing period) tune the UAnderson
        // acceleration; they are positive integers, read leniently (int or
        // double), and are only meaningful for the UAnderson acceleration,
        // checked below. They are read by the algorithm from the model
        // parameters
        if (!is<real>(value)) {
          raise("the " + name + " parameter of the friction model '" + model +
                "' must be an integer");
        }
        const auto n = get<real>(throwing, model_parameters, name);
        if (n < 1.0 || n != std::floor(n)) {
          raise("the " + name + " parameter of the friction model '" + model +
                "' must be an integer greater than or equal to one");
        }
        anderson_found = true;
      } else if (name == "AccelerationTrigger" ||
                 name == "AccelerationPeriod") {
        // the trigger and the period tune the acceleration algorithms applying
        // them; they are positive integers, read leniently (int or double), the
        // per-algorithm minimum being enforced by the algorithm itself, and are
        // only meaningful when an acceleration algorithm is selected, checked
        // below. They are read by the selected algorithm from the model
        // parameters
        if (!is<real>(value)) {
          raise("the " + name + " parameter of the friction model '" + model +
                "' must be an integer");
        }
        const auto n = get<real>(throwing, model_parameters, name);
        if (n < 1.0 || n != std::floor(n)) {
          raise("the " + name + " parameter of the friction model '" + model +
                "' must be an integer greater than or equal to one");
        }
        acceleration_params_found = true;
      } else if (name == "AccelerationEpsilon") {
        // the scale of the underlying iteration tolerance entering the
        // degeneracy guards of the extrapolation formulas; it is a strictly
        // positive real, read by the selected algorithm from the model
        // parameters, and is only meaningful when an acceleration algorithm is
        // selected, checked below
        if (!is<real>(value)) {
          raise("the AccelerationEpsilon parameter of the friction model '" +
                model + "' must be a real");
        }
        const auto e =
            get<real>(throwing, model_parameters, "AccelerationEpsilon");
        if ((!std::isfinite(e)) || (e <= 0.0)) {
          raise(
              "the AccelerationEpsilon parameter must be strictly positive");
        }
        acceleration_params_found = true;
      } else if (name == "UzawaTolerance") {
        // the relative tolerance on the motion of the lagged semi-multipliers
        // of the outer Uzawa iteration of the augmented Lagrangian method: it
        // is a strictly positive real
        if (!is<real>(value)) {
          raise("the UzawaTolerance parameter of the friction model '" + model +
                "' must be a real");
        }
        const auto t = get<real>(throwing, model_parameters, "UzawaTolerance");
        if ((!std::isfinite(t)) || (t <= 0.0)) {
          raise("the UzawaTolerance parameter must be strictly positive");
        }
        uzawa_tolerance = t;
        uzawa_tolerance_found = true;
      } else if (name == "InteriorPointTheta" || name == "InteriorPointKappa" ||
                 name == "InteriorPointFloor" ||
                 name == "InteriorPointMargin") {
        // the schedule parameters of the interior point resolution of the
        // Coulomb friction law: they tune the log-barrier homotopy of the
        // ball section of the cone
        if (!is<real>(value)) {
          raise("the " + name + " parameter of the friction model '" + model +
                "' must be a real");
        }
        const auto v = get<real>(throwing, model_parameters, name);
        if (name == "InteriorPointTheta") {
          if (!(v > 0.0)) {
            raise("the InteriorPointTheta parameter must be positive");
          }
          ipm_parameters.theta = v;
        } else if (name == "InteriorPointKappa") {
          if (!(v > 0.0 && v < 1.0)) {
            raise("the InteriorPointKappa parameter must be in (0, 1)");
          }
          ipm_parameters.kappa = v;
        } else if (name == "InteriorPointFloor") {
          if (!(v > 0.0)) {
            raise("the InteriorPointFloor parameter must be positive");
          }
          ipm_parameters.floor = v;
        } else {
          if (!(v > 0.0 && v < interior_point_margin_max)) {
            raise("the InteriorPointMargin parameter must be in (0, 1e-3)");
          }
          ipm_parameters.margin = v;
        }
        ipm_params_found = true;
      } else if (name == "InteriorPointBarrierStiffness") {
        // the barrier stiffness at the start of the schedule: the barrier
        // Hessian at the center of the balls is theta times it, divided by the
        // stiffness of the nodes
        if (!is<real>(value)) {
          raise(
              "the InteriorPointBarrierStiffness parameter of the friction "
              "model '" +
              model + "' must be a real");
        }
        const auto s = get<real>(throwing, model_parameters,
                                 "InteriorPointBarrierStiffness");
        if (!(s > 0.0)) {
          raise(
              "the InteriorPointBarrierStiffness parameter must be "
              "strictly positive");
        }
        ipm_parameters.barrier_stiffness = s;
        ipm_params_found = true;
      } else {
        raise("unknown parameter '" + name + "' of the friction model '" +
              model +
              "': expected 'Method', 'FrictionCoefficient', "
              "'Acceleration', 'AndersonMethodOrder', "
              "'AndersonAlternance', 'AccelerationTrigger', "
              "'AccelerationPeriod', 'AccelerationEpsilon', 'UzawaTolerance', "
              "'InteriorPointTheta', "
              "'InteriorPointKappa', 'InteriorPointFloor', "
              "'InteriorPointMargin' or 'InteriorPointBarrierStiffness'");
      }
    }
    if (!coefficient_found) {
      raise(
          "the Coulomb friction model requires the FrictionCoefficient "
          "parameter");
    }
    // the InteriorPoint* parameters of the friction model tune the schedule of
    // the friction-only interior point resolution
    if (ipm_params_found && (method != "InteriorPoint")) {
      raise(
          "the InteriorPoint* parameters of the friction model are only "
          "meaningful for the InteriorPoint friction resolution method");
    }
    if (method != "AugmentedLagrangian") {
      // the interior point resolution of the Coulomb friction law: the
      // augmented Lagrangian machinery
      // is not part of it: the acceleration of the outer Uzawa iteration and
      // its tolerances are rejected, and the acceleration algorithm is not
      // created
      if (acceleration_found || anderson_found || acceleration_params_found ||
          uzawa_tolerance_found) {
        raise(
            "the Acceleration, Anderson, AccelerationTrigger, "
            "AccelerationPeriod, AccelerationEpsilon and UzawaTolerance "
            "parameters are only meaningful for the AugmentedLagrangian "
            "friction resolution method");
      }
      friction_acceleration = "None";
    }
    // the Anderson parameters tune the UAnderson acceleration: they are only
    // meaningful when it is selected
    if (anderson_found && friction_acceleration != "UAnderson") {
      raise(
          "the AndersonMethodOrder and AndersonAlternance parameters of the "
          "friction model are only meaningful for the UAnderson acceleration "
          "of the AugmentedLagrangian friction resolution method");
    }
    // the trigger, the period and the degeneracy scale tune the acceleration
    // algorithms: they are only meaningful when an acceleration is selected
    if (acceleration_params_found && friction_acceleration == "None") {
      raise(
          "the AccelerationTrigger, AccelerationPeriod and "
          "AccelerationEpsilon parameters of the friction model are only "
          "meaningful for the acceleration algorithms of the "
          "AugmentedLagrangian friction resolution method");
    }
    // the acceleration algorithm reads its own parameters from the friction
    // model dictionary and may refuse them: it is created before the members are
    // assigned, so that a failure leaves the constraint unchanged. Note that
    // uzawa_tolerance_found is only meaningful with an acceleration: it sets the
    // change of the directions under which they are no longer extrapolated
    static_cast<void>(uzawa_tolerance_found);
    auto new_acceleration = decltype(this->acceleration){};
    if (friction_acceleration != "None") {
      new_acceleration =
          make_acceleration_algorithm(friction_acceleration, model_parameters);
    }
    this->friction_model = model;
    this->friction_coefficient = coefficient;
    this->friction_method = method;
    this->friction_acceleration = friction_acceleration;
    this->uzawa_tolerance = uzawa_tolerance;
    this->interior_point_parameters = ipm_parameters;
    this->acceleration = std::move(new_acceleration);
  }  // end of RigidBodyUnilateralContact::parseFrictionModel

  bool RigidBodyUnilateralContact::setFrictionModel(
      Context& ctx, const Parameters& fm) noexcept {
    try {
      this->parseFrictionModel(attributes::Throwing{}, fm);
      return true;
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
  }  // end of RigidBodyUnilateralContact::setFrictionModel

  bool RigidBodyUnilateralContact::defineRigidBody(
      Context& ctx, std::unique_ptr<AbstractRigidBody2D> b) noexcept {
    if (b.get() == nullptr) {
      return ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: invalid rigid body");
    }
    if (this->mesh_dimension != 2) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: the rigid body is "
          "two dimensional, whereas the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    return this->setRigidBody(ctx, RigidBodyHandle(std::move(b)), false);
  }  // end of defineRigidBody

  bool RigidBodyUnilateralContact::defineRigidBody(
      Context& ctx, std::unique_ptr<AbstractRigidBody3D> b) noexcept {
    if (b.get() == nullptr) {
      return ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: invalid rigid body");
    }
    if (this->mesh_dimension != 3) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: the rigid body is "
          "three dimensional, whereas the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    return this->setRigidBody(ctx, RigidBodyHandle(std::move(b)), false);
  }  // end of defineRigidBody

  bool RigidBodyUnilateralContact::defineRigidBody(Context& ctx,
                                                   RigidBodyHandle b) noexcept {
    if (b.dimension() != this->mesh_dimension) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: the rigid body is " +
          std::to_string(b.dimension()) +
          " dimensional, whereas the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    return this->setRigidBody(ctx, std::move(b), false);
  }  // end of defineRigidBody

  bool RigidBodyUnilateralContact::defineRigidBody(
      Context& ctx,
      const mfem::Mesh& mesh,
      std::vector<size_type> boundary_attributes,
      const bool reverse_normals) noexcept {
#ifdef MFEM_USE_MPI
    // the boundary elements of a parallel mesh are distributed over the
    // processes: the body would differ from one process to the next. The body
    // shall be built from a sequential mesh, replicated on all the processes,
    // see MeshRigidBody2D and MeshRigidBody3D
    if (dynamic_cast<const mfem::ParMesh*>(&mesh) != nullptr) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: a parallel mesh "
          "cannot be used to build a rigid body: the body shall be built "
          "from a sequential mesh, replicated on all the processes");
      return false;
    }
#endif /* MFEM_USE_MPI */
    if (mesh.SpaceDimension() != static_cast<int>(this->mesh_dimension)) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBody: the spatial dimension "
          "of the mesh is " +
          std::to_string(mesh.SpaceDimension()) +
          ", whereas the spatial dimension of the mesh of the constraint is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    // building the rigid body extracts the facets and allocates: an exception
    // is reported here instead of terminating the process, see the A34 audit
    // finding
    try {
      if (this->mesh_dimension == 2) {
        auto body = std::make_unique<MeshRigidBody2D>(
            mesh, boundary_attributes, reverse_normals, std::nullopt);
        return this->setRigidBody(ctx, RigidBodyHandle(std::move(body)),
                                  false);
      }
      auto body = std::make_unique<MeshRigidBody3D>(
          mesh, boundary_attributes, reverse_normals, std::nullopt);
      return this->setRigidBody(ctx, RigidBodyHandle(std::move(body)), false);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of defineRigidBody

  bool RigidBodyUnilateralContact::setRigidBody(Context& ctx,
                                                RigidBodyHandle b,
                                                const bool orient) {
    // keep the previous state so that a failure leaves the constraint
    // unchanged: `buildCandidateRows` commits the candidate data only on
    // success, but the rigid body and the orientation flag are assigned here.
    // buildCandidateRows is not noexcept: it allocates, so an allocation
    // failure is caught here and reported instead of terminating the process,
    // see the A34 audit finding
    try {
      auto previous_rigid_body = this->rigid_body;
      const auto previous_orient_normals = this->orient_normals;
      auto previous_candidate_matrix =
          std::make_unique<mfem::SparseMatrix>(*(this->candidate_matrix));
      auto previous_row_sigmas = this->row_sigmas;
      auto previous_row_gaps = this->row_gaps;
      auto previous_active_rows = this->active_rows;
      auto previous_saved_active_rows = this->saved_active_rows;
      const auto previous_motion_version = this->motion_version;
      this->rigid_body = std::move(b);
      this->orient_normals = orient;
      auto success = false;
      try {
        success = this->buildCandidateRows(ctx, orient);
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(ctx);
      }
#ifdef MFEM_USE_MPI
      // the candidate rows may be impossible to build on some processes only,
      // e.g. if the normal of the rigid body vanishes at a node: the status
      // must be the same on all the processes, else the constraint would be
      // added to the problem by some of them only, which would wait for the
      // others forever
      if (this->comm != MPI_COMM_NULL) {
        const auto global_success = isTrueOnAllProcesses(this->comm, success);
        if (success && !global_success) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::setRigidBody: the candidate rows "
              "could not be built on one of the MPI processes");
        }
        success = global_success;
      }
#endif /* MFEM_USE_MPI */
      if (!success) {
        this->rigid_body = std::move(previous_rigid_body);
        this->orient_normals = previous_orient_normals;
        this->candidate_matrix = std::move(previous_candidate_matrix);
        this->row_sigmas = std::move(previous_row_sigmas);
        this->row_gaps = std::move(previous_row_gaps);
        this->active_rows = std::move(previous_active_rows);
        this->saved_active_rows = std::move(previous_saved_active_rows);
        this->motion_version = previous_motion_version;
        this->rebuildExposedData();
      }
      return success;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of setRigidBody

  void RigidBodyUnilateralContact::setSmallStrainHypothesis(const bool b) {
    this->small_strain = b;
  }  // end of setSmallStrainHypothesis

  void RigidBodyUnilateralContact::setDiscretization(const std::string& d) {
    if ((d != node_to_segment_discretization_name) &&
        (d != mortar_discretization_name)) {
      raise("RigidBodyUnilateralContact::setDiscretization: invalid "
            "discretization '" +
            d + "': expected '" + node_to_segment_discretization_name +
            "' or '" + mortar_discretization_name + "'");
    }
    if (this->rigid_body.has_value()) {
      raise("RigidBodyUnilateralContact::setDiscretization: the discretization "
            "shall be set before the rigid body is defined, the candidate "
            "rows being built with it");
    }
    this->discretization = d;
  }  // end of setDiscretization

  bool RigidBodyUnilateralContact::defineRigidBodyOuterSurface(
      Context& ctx,
      std::function<real(real, real, real)> f,
      std::function<real(real, real, real)> df_dx,
      std::function<real(real, real, real)> df_dy) noexcept {
    // an empty user function would only fail at evaluation time, with a
    // misleading error about a vanishing normal: it is rejected here, see
    // the A28 audit finding
    if ((!f) || (!df_dx) || (!df_dy)) {
      return ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions must not be empty");
    }
    if (this->mesh_dimension != 2) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions taking three arguments (x, y, t) are meant for "
          "two dimensional meshes, whereas the spatial dimension of the "
          "mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    // building the rigid body allocates: an allocation failure is reported
    // here instead of terminating the process, see the A34 audit finding
    try {
      auto b = std::make_unique<GeneralRigidBody2D>(
          [f = std::move(f)](const Point<2>& x, const real t) {
            return f(x[0], x[1], t);
          },
          [df_dx = std::move(df_dx), df_dy = std::move(df_dy)](
              const Point<2>& x, const real t) {
            return tfel::math::makeTVector2D(df_dx(x[0], x[1], t),
                                             df_dy(x[0], x[1], t));
          });
      return this->setRigidBody(ctx, RigidBodyHandle(std::move(b)), true);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of defineRigidBodyOuterSurface

  bool RigidBodyUnilateralContact::defineRigidBodyOuterSurface(
      Context& ctx,
      std::function<real(real, real, real, real)> f,
      std::function<real(real, real, real, real)> df_dx,
      std::function<real(real, real, real, real)> df_dy,
      std::function<real(real, real, real, real)> df_dz) noexcept {
    // an empty user function would only fail at evaluation time, with a
    // misleading error about a vanishing normal: it is rejected here, see
    // the A28 audit finding
    if ((!f) || (!df_dx) || (!df_dy) || (!df_dz)) {
      return ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions must not be empty");
    }
    if (this->mesh_dimension != 3) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::defineRigidBodyOuterSurface: the "
          "surface functions taking four arguments (x, y, z, t) are meant "
          "for three dimensional meshes, whereas the spatial dimension of "
          "the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    // building the rigid body allocates: an allocation failure is reported
    // here instead of terminating the process, see the A34 audit finding
    try {
      auto b = std::make_unique<GeneralRigidBody3D>(
          [f = std::move(f)](const Point<3>& x, const real t) {
            return f(x[0], x[1], x[2], t);
          },
          [df_dx = std::move(df_dx), df_dy = std::move(df_dy),
           df_dz = std::move(df_dz)](const Point<3>& x, const real t) {
            return tfel::math::makeTVector3D(df_dx(x[0], x[1], x[2], t),
                                             df_dy(x[0], x[1], x[2], t),
                                             df_dz(x[0], x[1], x[2], t));
          });
      return this->setRigidBody(ctx, RigidBodyHandle(std::move(b)), true);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of defineRigidBodyOuterSurface

  bool RigidBodyUnilateralContact::buildCandidateRows(Context& ctx,
                                                      const bool orient) {
    // the mortar discretization builds its rows by integration over the
    // contact elements, see issue #553
    if (this->isMortar()) {
      return this->buildCandidateRowsMortar(ctx, orient);
    }
    const auto getOrientation =
        [&ctx, orient](const real dot) -> std::optional<real> {
      if (!orient) {
        // the normal of the rigid body is outward and the distance is positive
        // outside the body, whatever the normal of the elastic boundary
        return -1.0;
      }
      // the sign of the surface function is free: the normal of the rigid body
      // outer surface is aligned with the outward normal of the elastic
      // boundary, which makes the initial gap positive
      if (tfel::math::ieee754::fpclassify(dot) == FP_ZERO) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::buildCandidateRows: the normal of "
            "the rigid body outer surface is orthogonal to the normal of "
            "the elastic boundary at one of the contacted boundary nodes");
        return std::nullopt;
      }
      return dot > 0.0 ? 1.0 : -1.0;
    };
    const auto n_rows = static_cast<int>(this->row_scales.size());
    // the candidate matrix and the row sigmas are built into locals and
    // committed to the members only on success: a failure part-way through the
    // loop used to leave `candidate_matrix` with `n_rows` rows while
    // `active_rows` and `row_gaps` were still empty, and
    // `rebuildExposedData`/`fillExposedRHS` index `active_rows[r]` for
    // `r < candidate_matrix->Height()`, hence an out-of-bounds read
    auto new_candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(n_rows, this->true_vsize);
    auto new_row_sigmas = std::vector<real>(n_rows);
    auto new_row_normals =
        std::vector<mfem::Vector>(n_rows, mfem::Vector(this->mesh_dimension));
    for (int r = 0; r != n_rows; ++r) {
      const auto& x = this->row_coordinates[r];
      const auto& n_b = this->row_boundary_normals[r];
      // normal of the rigid body outer surface at the initial time, used to
      // define the contact normal, which is frozen (small sliding
      // linearization)
      auto n_r = mfem::Vector(this->mesh_dimension);
      auto sigma = real{};
      if (this->mesh_dimension == 2) {
        const Point<2> x2 = tfel::math::makeTVector2D(x[0], x[1]);
        const Point<2> nb2 = tfel::math::makeTVector2D(n_b[0], n_b[1]);
        const Point<2> n = this->rigid_body->normal(x2, 0.0);
        const auto n_norm = tfel::math::norm(n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::buildCandidateRows: the normal of "
              "the rigid body outer surface vanishes at one of the contacted "
              "boundary nodes");
          return false;
        }
        const auto orientation = getOrientation(n | nb2);
        if (!orientation) {
          return false;
        }
        sigma = *orientation;
        const Point<2> nr = sigma * n / n_norm;
        for (int d = 0; d != 2; ++d) {
          n_r[d] = nr[d];
        }
      } else {
        const Point<3> x3 = tfel::math::makeTVector3D(x[0], x[1], x[2]);
        const Point<3> nb3 = tfel::math::makeTVector3D(n_b[0], n_b[1], n_b[2]);
        const Point<3> n = this->rigid_body->normal(x3, 0.0);
        const auto n_norm = tfel::math::norm(n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::buildCandidateRows: the normal of "
              "the rigid body outer surface vanishes at one of the contacted "
              "boundary nodes");
          return false;
        }
        const auto orientation = getOrientation(n | nb3);
        if (!orientation) {
          return false;
        }
        sigma = *orientation;
        const Point<3> nr = sigma * n / n_norm;
        for (int d = 0; d != 3; ++d) {
          n_r[d] = nr[d];
        }
      }
      new_row_sigmas[r] = sigma;
      new_row_normals[r] = n_r;
      for (int d = 0; d != this->mesh_dimension; ++d) {
        // the components of the unit normal which are only round-off errors
        // are dropped, see `buildNormalConstraints`
        if (std::abs(n_r[d]) > discarded_component_tolerance) {
          new_candidate_matrix->Add(r, this->row_dofs[r][d],
                                    this->row_scales[r] * n_r[d]);
        }
      }
    }
    new_candidate_matrix->Finalize();
    // the gaps are computed into a local vector: the members are committed
    // only once the whole build succeeded, so that a failure leaves the
    // constraint unchanged, see the A33 audit finding
    auto new_row_gaps = std::vector<real>(n_rows);
    if (!this->computeRowGaps(ctx, 0.0, new_row_sigmas, new_row_gaps)) {
      return false;
    }
    // the build succeeded: commit the locals to the members, so that
    // `candidate_matrix`, `row_sigmas`, `row_gaps` and `active_rows` are
    // always consistent. rebuildExposedData may still throw on an allocation
    // failure: the exception is caught by setRigidBody, see the A34 audit
    // finding
    this->candidate_matrix = std::move(new_candidate_matrix);
    this->row_sigmas = std::move(new_row_sigmas);
    this->row_normals = std::move(new_row_normals);
    this->row_gaps = std::move(new_row_gaps);
    // the active set is initially empty: the constraint is activated by the
    // active-set method implemented in `ConstrainedNewtonSolver`, starting
    // from an unconstrained trial solve
    this->active_rows.assign(n_rows, 0);
    this->saved_active_rows = this->active_rows;
    // remember the motion version to detect that a motion is added after the
    // rigid body has been given to the constraint (see
    // `updateConstraintValue`)
    this->motion_version = this->rigid_body->motionVersion();
    this->rebuildExposedData();
    return true;
  }  // end of buildCandidateRows

  bool RigidBodyUnilateralContact::refreshContactNormals(Context& ctx) {
    // the normal of the rigid body outer surface is evaluated again at the
    // reference position of each node and at the current time, as the gap:
    // the contact normal follows the motion of the rigid body under the
    // finite strain hypothesis, see updateConstraintValue. The sigmas and
    // the row scales are kept: they are fixed by the initial evaluation of
    // the normals, see buildCandidateRows
    const auto n_rows = this->candidate_matrix->Height();
    // the matrix is built into a local and committed on success, so that a
    // failure leaves the constraint unchanged, see the A33 audit finding
    auto new_candidate_matrix = std::make_unique<mfem::SparseMatrix>(
        n_rows, this->candidate_matrix->Width());
    auto new_row_normals =
        std::vector<mfem::Vector>(n_rows, mfem::Vector(this->mesh_dimension));
    for (int r = 0; r != n_rows; ++r) {
      const auto& x = this->row_coordinates[r];
      auto n_r = mfem::Vector(this->mesh_dimension);
      if (this->mesh_dimension == 2) {
        const Point<2> x2 = tfel::math::makeTVector2D(x[0], x[1]);
        const Point<2> n = this->rigid_body->normal(x2, this->current_time);
        const auto n_norm = tfel::math::norm(n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          // the normal is undefined when the reference position of the node
          // lies at the centre of the body: the indenter centre crossing a
          // candidate point at deep indentation. The stored normal is kept:
          // the row remains geometrically valid and the gap, evaluated at
          // the deformed position, still decides the membership (issue
          // #595)
          n_r = this->row_normals[r];
        } else {
          const Point<2> nr = this->row_sigmas[r] * n / n_norm;
          for (int d = 0; d != 2; ++d) {
            n_r[d] = nr[d];
          }
        }
      } else {
        const Point<3> x3 = tfel::math::makeTVector3D(x[0], x[1], x[2]);
        const Point<3> n = this->rigid_body->normal(x3, this->current_time);
        const auto n_norm = tfel::math::norm(n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          // the normal is undefined when the reference position of the node
          // lies at the centre of the body: the indenter centre crossing a
          // candidate point at deep indentation. The stored normal is kept:
          // the row remains geometrically valid and the gap, evaluated at
          // the deformed position, still decides the membership (issue
          // #595)
          n_r = this->row_normals[r];
        } else {
          const Point<3> nr = this->row_sigmas[r] * n / n_norm;
          for (int d = 0; d != 3; ++d) {
            n_r[d] = nr[d];
          }
        }
      }
      new_row_normals[r] = n_r;
      for (int d = 0; d != this->mesh_dimension; ++d) {
        // the components of the unit normal which are only round-off errors
        // are dropped, as in buildCandidateRows
        if (std::abs(n_r[d]) > discarded_component_tolerance) {
          new_candidate_matrix->Add(r, this->row_dofs[r][d],
                                    this->row_scales[r] * n_r[d]);
        }
      }
    }
    new_candidate_matrix->Finalize();
    this->candidate_matrix = std::move(new_candidate_matrix);
    this->row_normals = std::move(new_row_normals);
    return true;
  }  // end of refreshContactNormals

  bool RigidBodyUnilateralContact::computeRowGaps(
      Context& ctx,
      const real t,
      const std::vector<real>& row_sigmas,
      std::vector<real>& row_gaps_out) noexcept {
    if (!this->rigid_body) {
      return true;
    }
    // the distance function of the general bodies is user-supplied: a
    // throwing call is registered, never propagated out of this noexcept
    // function, see the A34 pattern
    try {
      for (std::size_t r = 0; r != row_gaps_out.size(); ++r) {
        const auto& x = this->row_coordinates[r];
        // signed distance between the reference position of the node and the
        // rigid body outer surface at time `t`, positive as long as the node
        // does not penetrate the rigid body
        auto d = real{};
        if (this->mesh_dimension == 2) {
          d = this->rigid_body->distance(tfel::math::makeTVector2D(x[0], x[1]),
                                         t);
        } else {
          d = this->rigid_body->distance(
              tfel::math::makeTVector3D(x[0], x[1], x[2]), t);
        }
        if (!std::isfinite(d)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::computeRowGaps: the signed distance "
              "to the rigid body outer surface is not finite at one of the "
              "contacted boundary nodes");
          return false;
        }
        row_gaps_out[r] = scaledGap(this->row_scales[r], row_sigmas[r], d);
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of computeRowGaps

  bool RigidBodyUnilateralContact::updateConstraintValue(
      Context& ctx, const real t) noexcept {
    try {
      if (!this->rigid_body) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::updateConstraintValue: the rigid "
            "body must be defined with defineRigidBody or "
            "defineRigidBodyOuterSurface before the constraint is used");
        return false;
      }
      // the motion of the rigid body may have been added after the rigid
      // body was given to the constraint: the contact normal, frozen at the
      // initial time, must then be refreshed. The active set is reset and
      // rebuilt by the active-set method
      if (this->rigid_body->motionVersion() != this->motion_version) {
        if (!this->buildCandidateRows(ctx, this->orient_normals)) {
          return false;
        }
      }
      // the gap may depend on the time at the end of the time step: the gaps
      // are computed into a local vector and committed on success, so that a
      // failure leaves the previous gaps intact, see the A33 audit finding
      this->current_time = t;
      this->previous_gap_error = std::numeric_limits<real>::infinity();
      this->previous_normal_change = std::numeric_limits<real>::infinity();
      this->has_released_rows = false;
      this->single_row_updates = false;
      this->visited_active_sets.clear();
      this->single_status_updates = false;
      this->visited_statuses.clear();
      if (this->isMortar()) {
        // the rows and the weighted gaps of the mortar discretization are
        // rebuilt at the reference position of the quadrature points: under
        // the finite strain hypothesis, the normal of the rigid body outer
        // surface follows the motion of the body, as the node-to-segment
        // normals, and the rows are rebuilt with it; under the small strain
        // hypothesis, the rows are frozen at their initial evaluation and
        // only the weighted gaps are refreshed, see the class documentation
        auto new_matrix = std::unique_ptr<mfem::SparseMatrix>{};
        auto new_normals = std::vector<mfem::Vector>{};
        auto new_gaps = this->row_gaps;
        auto normal_change = real{};
        auto gap_change = real{};
        if (!this->computeMortarQuadrature(ctx, t, nullptr, !this->small_strain,
                                           new_matrix, new_normals, new_gaps,
                                           normal_change, gap_change)) {
          return false;
        }
        if (!this->small_strain) {
          this->candidate_matrix = std::move(new_matrix);
          this->row_normals = std::move(new_normals);
        }
        this->row_gaps = std::move(new_gaps);
        if (!this->small_strain) {
          // the candidate rows have been rebuilt: the exposed rows are rebuilt
          // with them, see rebuildExposedData
          this->rebuildExposedData();
        } else {
          this->fillExposedRHS();
        }
        return true;
      }
      // the contact normal follows the motion of the rigid body under the
      // finite strain hypothesis: it is evaluated again at the reference
      // position of the nodes and at the time at the end of the time step,
      // as the gap. Under the small strain hypothesis, it is frozen at its
      // initial evaluation, see the class documentation
      auto contact_normals_refreshed = false;
      if (!this->small_strain) {
        if (!this->refreshContactNormals(ctx)) {
          return false;
        }
        contact_normals_refreshed = true;
      }
      // the gap may depend on the time at the end of the time step: the gaps
      // are computed into a local vector and committed on success, so that a
      // failure leaves the previous gaps intact, see the A33 audit finding
      auto new_row_gaps = this->row_gaps;
      if (!this->computeRowGaps(ctx, t, this->row_sigmas, new_row_gaps)) {
        return false;
      }
      this->row_gaps = std::move(new_row_gaps);
      if (contact_normals_refreshed) {
        // the candidate rows have been rebuilt: the exposed rows are rebuilt
        // with them, see rebuildExposedData
        this->rebuildExposedData();
      } else {
        this->fillExposedRHS();
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateConstraintValue

  bool RigidBodyUnilateralContact::refreshRowGeometry(
      Context& ctx,
      const mfem::Vector& u,
      std::vector<real>& distances,
      real& normal_change,
      real& gap_change) noexcept {
    // the distances and the normals at the deformed position of the nodes
    // are computed first, so that the candidate rows and the row gaps are
    // left unchanged on failure, see the A33 audit finding. The body
    // allocates and calls the user-supplied distance and normal functions
    // of the general bodies: a throwing call is registered, never propagated
    // out of this noexcept function, see the A34 pattern
    try {
      distances.clear();
      distances.reserve(this->row_dofs.size());
      auto new_normals = std::vector<mfem::Vector>{};
      new_normals.reserve(this->row_dofs.size());
      normal_change = real{};
      gap_change = real{};
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto& dofs = this->row_dofs[r];
        auto d = real{};
        auto n_r = mfem::Vector(this->mesh_dimension);
        if (this->mesh_dimension == 2) {
          const auto& x = this->row_coordinates[r];
          const auto x2 =
              tfel::math::makeTVector2D(x[0] + u[dofs[0]], x[1] + u[dofs[1]]);
          d = this->rigid_body->distance(x2, this->current_time);
          const Point<2> n = this->rigid_body->normal(x2, this->current_time);
          const auto n_norm = tfel::math::norm(n);
          // the normal is undefined at the centre of the body: the stored
          // normal is kept, which leaves the row unchanged
          if (std::isfinite(n_norm) &&
              (tfel::math::ieee754::fpclassify(n_norm) != FP_ZERO)) {
            const Point<2> nr = this->row_sigmas[r] * n / n_norm;
            for (int k = 0; k != 2; ++k) {
              n_r[k] = nr[k];
            }
          } else {
            n_r = this->row_normals[r];
          }
          // diagnostic of the row geometry, see finding 8.1 of the audit of the
          // RigidBodyContact code: enabled by the MFEM_MGIS_CONTACT_DEBUG
          // environment variable, it reports the deformed position, the signed
          // distance and the contact normal of the row, for the
          // deep-indentation work item tracked as issue #595. It is off by
          // default
          static const bool debug =
              std::getenv("MFEM_MGIS_CONTACT_DEBUG") != nullptr;
          if (debug) {
            std::cerr << "row " << r << ": p (" << x2[0] << ", " << x2[1]
                      << ") d " << d << " sigma " << this->row_sigmas[r]
                      << " n_r (" << n_r[0] << ", " << n_r[1] << ")"
                      << std::endl;
          }
        } else {
          const auto& x = this->row_coordinates[r];
          const auto x3 = tfel::math::makeTVector3D(
              x[0] + u[dofs[0]], x[1] + u[dofs[1]], x[2] + u[dofs[2]]);
          d = this->rigid_body->distance(x3, this->current_time);
          const Point<3> n = this->rigid_body->normal(x3, this->current_time);
          const auto n_norm = tfel::math::norm(n);
          if (std::isfinite(n_norm) &&
              (tfel::math::ieee754::fpclassify(n_norm) != FP_ZERO)) {
            const Point<3> nr = this->row_sigmas[r] * n / n_norm;
            for (int k = 0; k != 3; ++k) {
              n_r[k] = nr[k];
            }
          } else {
            n_r = this->row_normals[r];
          }
        }
        if (!std::isfinite(d)) {
          // this function takes a Context and shall not throw: the failure is
          // registered and signalled by the false return value, like in
          // `updateActiveSet`
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::refreshRowGeometry: the signed "
              "distance to the rigid body outer surface is not finite at one "
              "of "
              "the contacted boundary nodes");
          return false;
        }
        distances.push_back(d);
        new_normals.push_back(std::move(n_r));
        for (int k = 0; k != this->mesh_dimension; ++k) {
          normal_change =
              std::max(normal_change,
                       std::abs(new_normals[r][k] - this->row_normals[r][k]));
        }
      }
      // the candidate rows are rebuilt with the normals at the deformed
      // position of the nodes and committed on success, so that a failure
      // leaves the constraint unchanged, see the A33 audit finding. The sigmas
      // and the row scales are kept: they are fixed by the initial evaluation
      // of the normals, see buildCandidateRows
      auto new_candidate_matrix = std::make_unique<mfem::SparseMatrix>(
          this->candidate_matrix->Height(), this->candidate_matrix->Width());
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        for (int k = 0; k != this->mesh_dimension; ++k) {
          // the components of the unit normal which are only round-off errors
          // are dropped, as in buildCandidateRows
          if (std::abs(new_normals[r][k]) > discarded_component_tolerance) {
            new_candidate_matrix->Add(r, this->row_dofs[r][k],
                                      this->row_scales[r] * new_normals[r][k]);
          }
        }
      }
      new_candidate_matrix->Finalize();
      this->candidate_matrix = std::move(new_candidate_matrix);
      this->row_normals = std::move(new_normals);
      // the gaps `h_i n_r,i . u_i` are recomputed with the refreshed rows, so
      // that the right-hand side of the exposed rows stays consistent with the
      // contact normal: the residual of an exposed row reads
      // h_i sigma_i d(x_i + u_i, t), the residual of the continuous constraint
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto new_gap =
            scaledGap(this->row_scales[r], this->row_sigmas[r], distances[r]);
        gap_change =
            std::max(gap_change, std::abs(new_gap - this->row_gaps[r]));
        this->row_gaps[r] = this->gap_work[r] + new_gap;
      }
      this->updateRowBodyDisplacements(u);
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::refreshRowGeometry

  void RigidBodyUnilateralContact::initializeRowStatus(
      const int r, const mfem::Vector& u, const real slip_tolerance) {
    if ((!this->hasFriction()) ||
        (this->sticking_rows.size() !=
         static_cast<std::size_t>(this->candidate_matrix->Height()))) {
      return;
    }
    // a node which enters the contact for the first time sticks during the next
    // internal solve, and its status is then decided from the forces of this
    // solve. A node which has left the contact during the same resolution slips
    // in the direction of its displacement: with the status it had when its
    // normal force became tensile, it would be released again, forever
    this->sticking_rows[r] = 1;
    if (this->released_rows[r] == 0) {
      return;
    }
    auto s = this->computeSlip(r, u);
    if (const auto n = s.Norml2(); n > slip_tolerance) {
      s *= 1.0 / n;
      this->row_semi_multipliers[r] = s;
      this->sticking_rows[r] = 0;
    }
  }  // end of RigidBodyUnilateralContact::initializeRowStatus

  int RigidBodyUnilateralContact::selectSingleRow(
      const std::vector<real>& values) const noexcept {
    const auto p = std::max_element(values.begin(), values.end());
    auto selected = (p != values.end()) && (*p > 0)
                        ? static_cast<int>(p - values.begin())
                        : -1;
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // the first of the processes holding the largest value is selected
      struct {
        double value;
        int rank;
      } local, global;
      local.value = selected != -1 ? static_cast<double>(*p) : 0.0;
      MPI_Comm_rank(this->comm, &(local.rank));
      MPI_Allreduce(&local, &global, 1, MPI_DOUBLE_INT, MPI_MAXLOC, this->comm);
      if (global.rank != local.rank) {
        selected = -1;
      }
    }
#endif /* MFEM_USE_MPI */
    return selected;
  }  // end of RigidBodyUnilateralContact::selectSingleRow

  std::vector<int> RigidBodyUnilateralContact::selectPenetratingRows(
      const std::vector<real>& penetrations) {
    const auto is_true_on_any_process = [this](const bool b) {
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        return isTrueOnAnyProcess(this->comm, b);
      }
#endif /* MFEM_USE_MPI */
      return b;
    };
    const auto has_released_rows_on_any_process =
        is_true_on_any_process(this->has_released_rows);
    if (!this->single_row_updates) {
      auto selected = std::vector<int>{};
      auto candidate = this->active_rows;
      // the updates do not cycle if an active set comes back with other
      // stick/slip statuses, which are thus part of the comparison
      const auto has_statuses =
          this->hasFriction() &&
          (this->sticking_rows.size() == candidate.size()) &&
          (this->released_rows.size() == candidate.size());
      for (std::size_t r = 0; r != penetrations.size(); ++r) {
        if (penetrations[r] > 0) {
          selected.push_back(static_cast<int>(r));
          // see initializeRowStatus
          candidate[r] = has_statuses && (this->released_rows[r] != 0) ? 2 : 1;
        } else if (has_statuses && (candidate[r] != 0) &&
                   (this->sticking_rows[r] == 0)) {
          candidate[r] = 2;
        }
      }
      if (!is_true_on_any_process((!selected.empty()) ||
                                  has_released_rows_on_any_process)) {
        return selected;
      }
      // the new active set is compared to the ones which have already been
      // submitted to a resolution
      auto cycle = false;
      for (const auto& v : this->visited_active_sets) {
        if (!is_true_on_any_process(v != candidate)) {
          cycle = true;
        }
      }
      if (!cycle) {
        this->visited_active_sets.push_back(std::move(candidate));
        return selected;
      }
      this->single_row_updates = true;
    }
    if (has_released_rows_on_any_process) {
      // a single change per iteration
      return {};
    }
    const auto r = this->selectSingleRow(penetrations);
    return r != -1 ? std::vector<int>{r} : std::vector<int>{};
  }  // end of RigidBodyUnilateralContact::selectPenetratingRows

  void RigidBodyUnilateralContact::selectStatusUpdates(
      std::vector<real>& violations,
      const std::vector<mfem::Vector>& directions) {
    const auto is_true_on_any_process = [this](const bool b) {
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        return isTrueOnAnyProcess(this->comm, b);
      }
#endif /* MFEM_USE_MPI */
      return b;
    };
    if (!is_true_on_any_process(
            std::any_of(violations.begin(), violations.end(),
                        [](const real v) { return v > real{}; }))) {
      return;
    }
    if (!this->single_status_updates) {
      const auto status = [this](const int r, const mfem::Vector& direction) {
        if ((this->mesh_dimension != 2) ||
            (direction.Size() != this->mesh_dimension)) {
          return char{2};
        }
        // the slip has only two directions in two dimensions
        const auto& n_r = this->row_normals[r];
        return direction[1] * n_r[0] - direction[0] * n_r[1] < real{} ? char{3}
                                                                      : char{2};
      };
      auto candidate = std::vector<char>(violations.size(), 0);
      for (std::size_t r = 0; r != violations.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto changes = violations[r] > real{};
        if (this->sticking_rows[r] != 0) {
          candidate[r] =
              changes ? status(static_cast<int>(r), directions[r]) : char{1};
        } else {
          candidate[r] = changes ? char{1}
                                 : status(static_cast<int>(r),
                                          this->row_semi_multipliers[r]);
        }
      }
      auto cycle = false;
      for (const auto& v : this->visited_statuses) {
        if (!is_true_on_any_process(v != candidate)) {
          cycle = true;
        }
      }
      if (!cycle) {
        this->visited_statuses.push_back(std::move(candidate));
        return;
      }
      this->single_status_updates = true;
    }
    const auto selected = this->selectSingleRow(violations);
    for (int r = 0; r != static_cast<int>(violations.size()); ++r) {
      if (r != selected) {
        violations[r] = real{};
      }
    }
  }  // end of RigidBodyUnilateralContact::selectStatusUpdates

  std::optional<bool> RigidBodyUnilateralContact::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    // the last estimate of the unknowns drives the folding of the exposed
    // rows into their right-hand side, see rebuildExposedData
    this->last_contact_u = u;
    // the scope 2 resolution: the contact membership emerges from the path
    // following of the reduced SOCCP (the normal complementarity is a
    // variable of the system): the membership bookkeeping is inert -- at a
    // settled state it would never settle a marginal node whose gap lives in
    // the barrier tail, and the outer loop would spin up to the cap -- and
    // the row geometry is refreshed by `refreshConstraintRows` at each
    // Newton iteration: the method reports no change
    if (this->hasInteriorPointContactResolution()) {
      return false;
    }
    try {
      // the contact membership is updated as usual, friction or not: the
      // normal contact of the friction path is the row of the coupled system
      // (the Signorini row of R5.03.52 enforces the gap at its fixed point,
      // the row multiplier being the normal force). The friction status
      // (stick/slip) is an outer decision of the friction state, see
      // updateFrictionState.
      // computing the gaps `h_i n_r,i . u_i` for all the candidate rows
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      // the nodes which interpenetrate are added to the active set. The
      // tolerance is relative to the largest displacement
      auto umax = u.Size() != 0 ? static_cast<real>(u.Normlinf()) : real{};
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        MPI_Allreduce(MPI_IN_PLACE, &umax, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_MAX, this->comm);
        // the active set may have changed on another process
        if (isTrueOnAnyProcess(this->comm,
                               std::isinf(this->previous_gap_error))) {
          this->previous_gap_error = std::numeric_limits<real>::infinity();
        }
      }
#endif /* MFEM_USE_MPI */
      auto changed = false;
      if (this->small_strain) {
        // the gap is measured at the reference position of the nodes: a node
        // belongs to the active set as soon as the constraint is violated
        auto penetrations = std::vector<real>(this->active_rows.size(), 0.0);
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          const auto penetration =
              (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
          if ((!this->active_rows[r]) &&
              (penetration > gap_tolerance * umax)) {
            penetrations[r] = penetration;
          }
        }
        for (const auto r : this->selectPenetratingRows(penetrations)) {
          this->active_rows[r] = 1;
          this->initializeRowStatus(r, u, gap_tolerance * umax);
          changed = true;
        }
      } else if (this->isMortar()) {
        // the gap is measured at the deformed position of the quadrature
        // points: a node belongs to the active set as soon as the weighted
        // gap is negative, i.e. as soon as the integrated gap penetrates the
        // rigid body, and the right-hand side of the exposed rows is
        // refreshed at each active-set iteration, so that the fixed point of
        // the iteration places the contact on the rigid body outer surface.
        // The weighted gaps, the row normals, the candidate rows and the row
        // gaps are refreshed by the mortar geometry helper, which commits
        // them on success only, so that the active set is left unchanged on
        // failure. The weighted gap of a row is divided by the nodal weight
        // of the dual basis: it is the effective gap, a length, which the
        // tolerances of the node-to-segment method apply to
        auto gap_settled = true;
        auto gap_error = real{};
        auto max_position = real{};
        auto gaps = std::vector<real>{};
        auto normal_change = real{};
        auto gap_change = real{};
        auto refreshed = this->refreshMortarRowGeometry(ctx, u, gaps,
                                                        normal_change,
                                                        gap_change);
        if (!refreshed) {
          return std::nullopt;
        }
        auto penetrations = std::vector<real>(this->active_rows.size(), 0.0);
        auto tolerances = std::vector<real>(this->active_rows.size(), 0.0);
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          // the effective gap: the weighted gap divided by the nodal weight
          const auto gap = gaps[r] / this->row_scales[r];
          // the position of the node: the distance is computed from the
          // deformed position of the node, as in the node-to-segment method
          auto position = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            position = std::max(position, std::abs(this->row_coordinates[r][d] +
                                                   u[this->row_dofs[r][d]]));
          }
          max_position = std::max(max_position, position);
          const auto tolerance =
              std::max(gap_tolerance * umax,
                       contact_roundoff_amplification *
                           std::numeric_limits<real>::epsilon() * position);
          tolerances[r] = tolerance;
          if ((!this->active_rows[r]) && (gap < -tolerance)) {
            penetrations[r] = -gap;
          }
        }
        for (const auto r : this->selectPenetratingRows(penetrations)) {
          this->active_rows[r] = 1;
          this->initializeRowStatus(r, u, gap_tolerance * umax);
          changed = true;
        }
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          const auto gap = gaps[r] / this->row_scales[r];
          const auto tolerance = tolerances[r];
          if (this->active_rows[r] && (this->exposed_normal_rows[r] < 0)) {
            // the row is withheld, the displacement of the node being imposed
            // by the Dirichlet boundary conditions: no iteration can change
            // its gap, as in the node-to-segment method
            continue;
          }
          if (this->active_rows[r] && (std::abs(gap) > tolerance)) {
            // the gap has not reached its fixed point yet: another active-set
            // iteration is required
            gap_settled = false;
          }
          if (this->active_rows[r]) {
            gap_error = std::max(gap_error, std::abs(gap));
          }
        }
        // the error on the gaps decreases at each iteration until it reaches
        // the level of the round-off errors, as in the node-to-segment method
        gap_settled = gap_settled ||
                      ((gap_error <= std::max(stagnation_tolerance * umax,
                                              stagnation_position_tolerance *
                                                  max_position)) &&
                       (gap_error >= this->previous_gap_error));
        this->previous_gap_error = (changed || this->has_released_rows)
                                       ? std::numeric_limits<real>::infinity()
                                       : gap_error;
        // the change of the row normals decreases at each iteration until it
        // reaches the level of the round-off errors, as in the node-to-segment
        // method: a normal which has not settled drives another active-set
        // iteration, so that the direction of the constraint follows the
        // deformed position of the contact
        auto normal_settled = (normal_change <= normal_tolerance);
        normal_settled =
            normal_settled ||
            ((normal_change <= stagnation_tolerance) &&
             (normal_change >= this->previous_normal_change));
        this->previous_normal_change =
            (changed || this->has_released_rows)
                ? std::numeric_limits<real>::infinity()
                : normal_change;
        this->has_released_rows = false;
        changed |= !gap_settled;
        changed |= !normal_settled;
        changed |= this->body_displacement_change >
                   std::max(gap_tolerance * umax,
                            100 * std::numeric_limits<real>::epsilon() *
                                max_position);
      } else {
        // the gap is measured at the deformed position of the nodes: a node
        // belongs to the active set as soon as it penetrates the rigid body,
        // and the right-hand side of the exposed rows is refreshed at each
        // active-set iteration, so that the fixed point of the iteration
        // places the nodes on the rigid body outer surface. The signed
        // distance is taken in the convention of the constraint, where it is
        // positive as long as the node does not penetrate the body. The
        // distances, the normals, the candidate rows and the row gaps are
        // refreshed by the shared geometry helper, which commits them on
        // success only, so that the active set is left unchanged on failure
        auto gap_settled = true;
        auto gap_error = real{};
        auto max_position = real{};
        auto distances = std::vector<real>{};
        // the largest change of the contact normal since the last refresh: it
        // drives another iteration, so that the direction of the constraint
        // follows the deformed position of the contact (consistent
        // linearization, issue #582). The fixed point of this normal iteration
        // is the solution of the active-set iteration, the fixed point of
        // which is independent of the normal, see the class documentation
        auto normal_change = real{};
        auto gap_change = real{};
        auto refreshed =
            this->refreshRowGeometry(ctx, u, distances, normal_change,
                                     gap_change);
#ifdef MFEM_USE_MPI
        if (this->comm != MPI_COMM_NULL) {
          // the selection of the rows below is a collective operation: a
          // failure on one process must be seen by all of them
          refreshed = isTrueOnAllProcesses(this->comm, refreshed);
        }
#endif /* MFEM_USE_MPI */
        if (!refreshed) {
          return std::nullopt;
        }
        auto penetrations = std::vector<real>(this->active_rows.size(), 0.0);
        auto tolerances = std::vector<real>(this->active_rows.size(), 0.0);
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          // signed distance in the convention of the constraint, at the
          // deformed position of the node
          const auto gap = -this->row_sigmas[r] * distances[r];
          // the distance is computed from the deformed position of the node:
          // it can not be more accurate than the round-off errors on its
          // coordinates, which are larger than the tolerance on the
          // displacements if those are small compared to the coordinates
          auto position = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            position = std::max(position, std::abs(this->row_coordinates[r][d] +
                                                   u[this->row_dofs[r][d]]));
          }
          max_position = std::max(max_position, position);
          const auto tolerance =
              std::max(gap_tolerance * umax,
                       contact_roundoff_amplification *
                           std::numeric_limits<real>::epsilon() * position);
          tolerances[r] = tolerance;
          if ((!this->active_rows[r]) && (gap < -tolerance)) {
            penetrations[r] = -gap;
          }
        }
        for (const auto r : this->selectPenetratingRows(penetrations)) {
          this->active_rows[r] = 1;
          this->initializeRowStatus(r, u, gap_tolerance * umax);
          changed = true;
        }
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          const auto gap = -this->row_sigmas[r] * distances[r];
          const auto tolerance = tolerances[r];
          if (this->active_rows[r] && (this->exposed_normal_rows[r] < 0)) {
            // the row is withheld, the displacement of the node being imposed
            // by the Dirichlet boundary conditions, see rebuildExposedData: no
            // iteration can change its gap. The rows activated above are not
            // mapped yet, but they already require another iteration
            continue;
          }
          if (this->active_rows[r] && (std::abs(gap) > tolerance)) {
            // the gap has not reached its fixed point yet: another active-set
            // iteration is required, else the nodes would not lie on the
            // rigid body outer surface
            gap_settled = false;
          }
          if (this->active_rows[r]) {
            gap_error = std::max(gap_error, std::abs(gap));
          }
        }
        // the error on the distances decreases at each iteration until it
        // reaches the level of the round-off errors
        gap_settled = gap_settled ||
                      ((gap_error <= std::max(stagnation_tolerance * umax,
                                              stagnation_position_tolerance *
                                                  max_position)) &&
                       (gap_error >= this->previous_gap_error));
        this->previous_gap_error = (changed || this->has_released_rows)
                                       ? std::numeric_limits<real>::infinity()
                                       : gap_error;
        // the change of the contact normal decreases at each iteration until
        // it reaches the level of the round-off errors, like the gap error: a
        // normal which has not settled drives another active-set iteration, so
        // that the direction of the constraint follows the deformed position
        // of the contact (consistent linearization, issue #582). The fixed
        // point of the normal iteration is the solution of the active-set
        // iteration, whose convergence is left unaffected
        // the change of the unit normal has no dimension: it is not compared to
        // a length, else the precision would depend on the units and on the
        // distance between the mesh and the origin
        auto normal_settled = (normal_change <= normal_tolerance);
        normal_settled =
            normal_settled ||
            ((normal_change <= stagnation_tolerance) &&
             (normal_change >= this->previous_normal_change));
        this->previous_normal_change =
            (changed || this->has_released_rows)
                ? std::numeric_limits<real>::infinity()
                : normal_change;
        this->has_released_rows = false;
        changed |= !gap_settled;
        changed |= !normal_settled;
        // the displacement of the material point of the body which a sticking
        // node follows depends on the position of the node if the body turns
        changed |= this->body_displacement_change >
                   std::max(gap_tolerance * umax,
                            100 * std::numeric_limits<real>::epsilon() *
                                max_position);
      }
      // diagnostic of the active-set iteration, see finding 8.1 of the audit
      // of the RigidBodyContact code: enabled by the MFEM_MGIS_CONTACT_DEBUG
      // environment variable, it reports the state of the active-set
      // iteration at the end of the update, for the deep-indentation work
      // item tracked as issue #595. It is off by default
      static const bool debug =
          std::getenv("MFEM_MGIS_CONTACT_DEBUG") != nullptr;
      if (debug) {
        const auto n_active =
            std::count_if(this->active_rows.begin(), this->active_rows.end(),
                          [](char v) { return v != 0; });
        std::cerr << "active-set update: rows "
                  << this->candidate_matrix->Height() << " active " << n_active
                  << " changed " << static_cast<int>(changed) << " t "
                  << this->current_time << " gap_err "
                  << this->previous_gap_error << " norm_change "
                  << this->previous_normal_change << std::endl;
      }
      // the statuses of the friction may have changed as well, see
      // updateFrictionState. The rebuild of the exposed data is a collective
      // operation in parallel computations of the mortar discretization: it
      // must therefore be decided on all the processes, else the processes
      // which rebuild would skip the collective of the others. The returned
      // value stays the local one: the solver reduces it across the processes
      auto rebuild = changed || this->are_exposed_data_outdated;
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        rebuild = isTrueOnAnyProcess(this->comm, rebuild);
      }
#endif /* MFEM_USE_MPI */
      if (rebuild) {
        this->rebuildExposedData();
      }
      return changed;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return std::nullopt;
    }
  }  // end of updateActiveSet

  bool RigidBodyUnilateralContact::refreshConstraintRows(
      Context& ctx, const mfem::Vector& u) noexcept {
    // the last estimate of the unknowns drives the folding of the exposed
    // rows into their right-hand side, see rebuildExposedData
    this->last_contact_u = u;
    try {
      // under the small strain hypothesis the gap is measured at the reference
      // position of the nodes: the rows of the constraint are constant with
      // respect to the unknowns and there is nothing to refresh. The rigid
      // body may be undefined: the rows are then empty or frozen, see
      // updateConstraintValue
      if (this->small_strain || !this->rigid_body.has_value()) {
        return true;
      }
      if (this->isMortar()) {
        // the distances and the normals at the deformed position of the
        // quadrature points are refreshed by the mortar geometry helper: the
        // active set is left untouched, it is decided by updateActiveSet at
        // the active-set iterations, as in the node-to-segment method
        std::vector<real> gaps;
        auto normal_change = real{};
        auto gap_change = real{};
        if (!this->refreshMortarRowGeometry(ctx, u, gaps, normal_change,
                                            gap_change)) {
          return false;
        }
        // the exposed rows and their right-hand side are rebuilt from the
        // refreshed candidate rows and gaps
        this->rebuildExposedData();
        return true;
      }
      // the distances, the normals, the candidate rows and the row gaps are
      // refreshed at the deformed position of the nodes: the active set is
      // left untouched, it is decided by updateActiveSet at the active-set
      // iterations. The Newton iteration on the coupled system then sees the
      // residual of the continuous constraint, whose tangent contains the
      // curvature term assembled by the enforcement: the iteration is
      // consistent, issue #582
      std::vector<real> distances;
      auto normal_change = real{};
      auto gap_change = real{};
      if (!this->refreshRowGeometry(ctx, u, distances, normal_change,
                                    gap_change)) {
        return false;
      }
      // the exposed rows and their right-hand side are rebuilt from the
      // refreshed candidate rows and gaps
      this->rebuildExposedData();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::refreshConstraintRows

  std::optional<bool> RigidBodyUnilateralContact::releaseTensileRows(
      Context& ctx,
      const mfem::Vector& row_multipliers,
      const real tolerance) noexcept {
    try {
      auto changed = false;
      auto tractions = std::vector<real>(this->active_rows.size(), 0.0);
      // the normal force conjugate to the exposed normal row of each active
      // candidate row: the exposed rows mix the normal and the tangential
      // rows of the friction path, so the force is read through the
      // exposed-row mapping rather than a running index. The multipliers may
      // predate the last membership change: an unmapped row is not released,
      // its force being unavailable for one iteration, as for the friction
      // bound, see ConstrainedNewtonSolver::fillConstraintFrictionMultipliers
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        // the normal force conjugate to the exposed normal row: the row is a
        // processor-local row or, in parallel computations of the mortar
        // discretization, a global row whose multiplier follows the multipliers
        // of the processor-local rows, see ConstrainedNewtonSolver
        real multiplier;
        const auto exposed = this->exposed_normal_rows[r];
        if ((exposed >= 0) && (exposed < row_multipliers.Size())) {
          multiplier = row_multipliers[exposed];
        } else {
          const auto gr =
              (static_cast<std::size_t>(r) < this->exposed_global_rows.size())
                  ? this->exposed_global_rows[static_cast<std::size_t>(r)]
                  : -1;
          const auto n_local = this->constraint_matrix->Height();
          if ((gr < 0) || (n_local + gr >= row_multipliers.Size())) {
            continue;
          }
          multiplier = row_multipliers[n_local + gr];
        }
        if (multiplier * this->row_scales[r] < -tolerance) {
          tractions[r] = -multiplier * this->row_scales[r];
        }
      }
      if (this->single_row_updates) {
        const auto selected = this->selectSingleRow(tractions);
        for (int r = 0; r != static_cast<int>(tractions.size()); ++r) {
          if (r != selected) {
            tractions[r] = 0;
          }
        }
      }
      for (int r = 0; r != static_cast<int>(tractions.size()); ++r) {
        if (tractions[r] > 0) {
          this->active_rows[r] = 0;
          if (r < static_cast<int>(this->released_rows.size())) {
            this->released_rows[r] = 1;
          }
          changed = true;
        }
      }
      this->has_released_rows = changed;
      // the rebuild of the exposed data is a collective operation in parallel
      // computations of the mortar discretization: the release must therefore
      // be decided on all the processes, else the processes which release a
      // row would skip the collective of the others. The returned value stays
      // the local one: the solver reduces it across the processes
      auto rebuild = changed;
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        rebuild = isTrueOnAnyProcess(this->comm, rebuild);
      }
#endif /* MFEM_USE_MPI */
      if (rebuild) {
        this->rebuildExposedData();
      }
      return changed;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return std::nullopt;
    }
  }  // end of RigidBodyUnilateralContact::releaseTensileRows

  void RigidBodyUnilateralContact::accumulateCurvatureHessian(
      mfem::SparseMatrix& hessian,
      const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    // the curvature term is a feature of the finite strain hypothesis: under
    // the small strain hypothesis the gap is measured at the reference
    // position of the nodes, the rows of the constraint are constant with
    // respect to the unknowns and their curvature vanishes
    if (this->small_strain || !this->rigid_body.has_value()) {
      return;
    }
    if (this->isMortar()) {
      // the curvature of the weighted rows of the mortar discretization, see
      // issue #553
      this->accumulateMortarCurvatureHessian(hessian, row_multipliers, u);
      return;
    }
    const auto n_rows = this->constraint_matrix->Height();
    // the multipliers are given in the order of the exposed rows, which the
    // active rows describe in the candidate row order, see rebuildExposedData
    if ((n_rows == 0) || (row_multipliers.Size() != n_rows)) {
      return;
    }
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      // the multiplier of the normal row of the node: the exposed rows mix
      // the normal and the tangential rows of the friction path, so the
      // multiplier is read through the exposed-row mapping. The tangential
      // rows carry no curvature: the slip is linear in the unknowns
      const auto exposed = this->exposed_normal_rows[r];
      if ((exposed < 0) || (exposed >= row_multipliers.Size())) {
        continue;
      }
      const auto lambda = row_multipliers[exposed];
      // the residual of the row reads c_r(u) = h_r sigma_r d(x_r + u_r, t):
      // its Hessian with respect to the unknowns is h_r sigma_r Hess d(x_r +
      // u_r, t), the curvature of the outer surface at the deformed position
      // of the node, weighted by the scale, the orientation factor and the
      // multiplier of the row
      this->addNodeCurvature(hessian, r, lambda * this->row_scales[r], u);
    }
  }  // end of RigidBodyUnilateralContact::accumulateCurvatureHessian

  void RigidBodyUnilateralContact::addNodeCurvature(
      mfem::SparseMatrix& hessian,
      const int r,
      const real normal_force,
      const mfem::Vector& u) const {
    const auto weight = normal_force * this->row_sigmas[r];
    if (weight == real{}) {
      return;
    }
    const auto& dofs = this->row_dofs[r];
    const auto& x = this->row_coordinates[r];
    if (this->mesh_dimension == 2) {
      const auto x2 =
          tfel::math::makeTVector2D(x[0] + u[dofs[0]], x[1] + u[dofs[1]]);
      const auto hess =
          this->rigid_body->distanceHessian(x2, this->current_time);
      // the bodies which do not provide the curvature of the signed
      // distance contribute nothing: the linearization is then incomplete,
      // quasi-Newton, the contact normal still following the deformed
      // position of the nodes
      if (!hess.has_value()) {
        return;
      }
      for (int k = 0; k != 2; ++k) {
        for (int l = 0; l != 2; ++l) {
          const auto v = weight * (*hess)(k, l);
          if (v != real{}) {
            hessian.Add(dofs[k], dofs[l], v);
          }
        }
      }
    } else {
      const auto x3 = tfel::math::makeTVector3D(
          x[0] + u[dofs[0]], x[1] + u[dofs[1]], x[2] + u[dofs[2]]);
      const auto hess =
          this->rigid_body->distanceHessian(x3, this->current_time);
      if (!hess.has_value()) {
        return;
      }
      for (int k = 0; k != 3; ++k) {
        for (int l = 0; l != 3; ++l) {
          const auto v = weight * (*hess)(k, l);
          if (v != real{}) {
            hessian.Add(dofs[k], dofs[l], v);
          }
        }
      }
    }
  }  // end of RigidBodyUnilateralContact::addNodeCurvature

  void RigidBodyUnilateralContact::rebuildExposedData() {
    const auto width = this->candidate_matrix->Width();
    const auto n_rows = this->candidate_matrix->Height();
    const auto n_tan = this->mesh_dimension - 1;
    // the friction state may not be initialized yet (the exposed data are
    // rebuilt at the beginning of the time step, before the friction state):
    // until then no tangential row is exposed. The interior point
    // resolution exposes no tangential row: the friction forces are the
    // unknowns of the extended coupled system, not the multipliers of the
    // stick rows
    const auto has_state =
        this->hasFriction() && !this->hasInteriorPointFriction() &&
        this->sticking_rows.size() == static_cast<std::size_t>(n_rows) &&
        this->row_reference_displacements.size() ==
            static_cast<std::size_t>(n_rows);
    // the multiplier rows of the coupled system shall not act on the
    // essential degrees of freedom, which the enforcement rejects: a row
    // acting only on them is wholly determined by the Dirichlet boundary
    // conditions and is withheld, the constraint being the boundary condition
    // itself. The friction force of such a node is the boundary reaction,
    // stripped from the essential degrees of freedom of the residual, see
    // ConstrainedNewtonSolver::computeResidual. The tangential rows of a node
    // are withheld one by one: a node of a symmetry plane still has to stick
    // in the other tangential direction. A row partially acting on the
    // essential degrees of freedom is folded: its essential columns are
    // removed from the exposed row and their action at the last estimate of
    // the unknowns is subtracted from its right-hand side, see the emission
    // of the rows below
    const auto& ess = this->contact_essential_dofs;
    // the essential degrees of freedom are sorted once, so that the test is a
    // binary search: the linear search was quadratic in the size of the
    // contact boundary times the number of Dirichlet degrees of freedom, see
    // finding 4.2 of the audit of the RigidBodyContact code
    auto ess_sorted = ess;
    std::sort(ess_sorted.begin(), ess_sorted.end());
    const auto is_essential = [&ess_sorted](const int col) noexcept {
      return std::binary_search(ess_sorted.begin(), ess_sorted.end(), col);
    };
#ifdef MFEM_USE_MPI
    const auto parallel_mortar =
        (this->comm != MPI_COMM_NULL) && this->isMortar();
#else
    const auto parallel_mortar = false;
#endif /* MFEM_USE_MPI */
    // in parallel computations, the rows whose columns span several processes
    // are emitted as global rows, whose columns must not be handled by
    // Dirichlet boundary conditions, local or remote: the essential degrees of
    // freedom owned by the other processes are gathered, numbered in the
    // global true degree of freedom numbering, so that the columns acting on
    // them are folded into the right-hand side, as the local ones. This is a
    // collective operation: rebuildExposedData is called on all the processes
    std::vector<int> ess_global_sorted;
    const auto is_essential_global = [&ess_global_sorted](const int g) noexcept {
      return std::binary_search(ess_global_sorted.begin(),
                                ess_global_sorted.end(), g);
    };
    const auto essential_value = [this](const int g) noexcept -> real {
      // the value of an essential degree of freedom at the last estimate of
      // the unknowns: the local ones are read from last_contact_u, the remote
      // ones from the gathered estimate, see syncMortarRemoteData
      if (this->isLocalMortarDof(g)) {
        return this->last_contact_u[g - static_cast<int>(this->true_dof_offset_local)];
      }
      return this->mortar_u_full[g];
    };
    // NOTE: the gather is performed on all the processes of a parallel mortar
    // computation, whether the local set of essential degrees of freedom is
    // empty or not: the contact boundary may meet the Dirichlet boundary on
    // one process only, and a process skipping the collective would
    // desynchronise the others
    if (parallel_mortar) {
      auto local_ess = std::vector<int>{};
      local_ess.reserve(ess.size());
      for (const auto d : ess) {
        local_ess.push_back(
            static_cast<int>(this->true_dof_offset_local + d));
      }
      auto rank = 0;
      auto size = 1;
      MPI_Comm_rank(this->comm, &rank);
      MPI_Comm_size(this->comm, &size);
      auto counts = std::vector<int>(static_cast<std::size_t>(size), 0);
      const auto n_local_ess = static_cast<int>(local_ess.size());
      MPI_Allgather(&n_local_ess, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    this->comm);
      auto displs = std::vector<int>(static_cast<std::size_t>(size), 0);
      auto total = 0;
      for (auto p = 0; p != size; ++p) {
        displs[static_cast<std::size_t>(p)] = total;
        total += counts[static_cast<std::size_t>(p)];
      }
      ess_global_sorted.resize(static_cast<std::size_t>(total));
      MPI_Allgatherv(local_ess.data(), static_cast<int>(local_ess.size()),
                     MPI_INT, ess_global_sorted.data(), counts.data(),
                     displs.data(), MPI_INT, this->comm);
      std::sort(ess_global_sorted.begin(), ess_global_sorted.end());
    }
    // the tangential rows of the mortar discretization are integrated over
    // the contact elements containing the node, see computeMortarTangentRows:
    // they replace the node-based tangential rows of the node-to-segment
    // discretization, which are exact when the contact normal is constant
    const auto integrated_tangents = this->isMortar() && has_state;
    auto normal_withheld = std::vector<char>(n_rows, 0);
    this->withheld_tangents.assign(n_rows, 0);
    if ((!ess.empty()) || parallel_mortar) {
      for (int r = 0; r != n_rows; ++r) {
        {
          auto any_free = false;
          if (parallel_mortar) {
            // the full row is read from row_full_entries: its columns act on
            // the degrees of freedom owned by this process and by the others
            for (const auto& [g, v] : this->row_full_entries[static_cast<std::size_t>(r)]) {
              if ((!is_essential_global(g)) && (v != real{})) {
                any_free = true;
                break;
              }
            }
            normal_withheld[r] =
                (!this->row_full_entries[static_cast<std::size_t>(r)].empty()) &&
                (!any_free);
          } else {
            for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
              if (!is_essential(this->candidate_matrix->GetRowColumns(r)[j])) {
                any_free = true;
                break;
              }
            }
            normal_withheld[r] =
                (this->candidate_matrix->RowSize(r) != 0) && (!any_free);
          }
        }
        if ((!integrated_tangents) && has_state &&
            this->sticking_rows[r] != 0) {
          mfem::Vector t1(this->mesh_dimension), t2(this->mesh_dimension);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          for (int k = 0; k != n_tan; ++k) {
            const auto& t = (k == 0) ? t1 : t2;
            auto any_free = false;
            for (int d = 0; d != this->mesh_dimension; ++d) {
              if ((std::abs(t[d]) > discarded_component_tolerance) &&
                  !is_essential(this->row_dofs[r][d])) {
                any_free = true;
                break;
              }
            }
            if (!any_free) {
              this->withheld_tangents[r] |= static_cast<char>(1 << k);
            }
          }
        }
      }
    }
    // the action of each exposed row on the essential degrees of freedom at
    // the last estimate of the unknowns: the columns acting on them are
    // removed from the exposed rows and their action is subtracted from the
    // right-hand side, see fillExposedRHS. The folding requires the last
    // estimate of the unknowns: it is disabled until one is seen, and the
    // rows then keep their essential columns, which the enforcement rejects
    const auto has_u =
        (this->last_contact_u.Size() == static_cast<int>(width));
    // the integrated tangential rows of the mortar discretization: they are
    // computed once and emitted below. The directions whose row acts wholly
    // on the essential degrees of freedom are withheld: the slip in that
    // direction is imposed by the Dirichlet boundary conditions and the
    // friction force is the boundary reaction, see
    // notifyEssentialContactDofs
    std::vector<std::vector<MortarTangentRow>> mortar_tangent_rows;
    if (integrated_tangents) {
      // a tangential direction whose folded row, the action on the free
      // degrees of freedom, is negligible with respect to the row before
      // folding carries no significant constraint: the direction is imposed
      // by the Dirichlet boundary conditions up to the accuracy of the
      // variation of the tangent across the contact elements, e.g. for a
      // node of a symmetry plane whose tangent lies along the cut, and the
      // friction force of the direction is the boundary reaction, as for
      // the withheld node-to-segment tangential rows. Exposing the folded
      // remnant would introduce a numerically degenerate constraint row in
      // the block of the exposed rows: its pivot in the elimination is tiny
      // and the elimination map is ill-conditioned, so that the particular
      // solution of the constraints is garbage and the resolution diverges,
      // see issue #553. The remnant is compared to the magnitude of the row
      // before the folding of the essential columns, see
      // MortarTangentRow::scale
      constexpr const auto withheld_tangent_relative_tolerance = real{1e-3};
      this->computeMortarTangentRows(mortar_tangent_rows);
      for (int r = 0; r != n_rows; ++r) {
        if ((!this->active_rows[r]) || (this->sticking_rows[r] == 0)) {
          continue;
        }
        for (int k = 0; k != n_tan; ++k) {
          const auto& tangent_row =
              mortar_tangent_rows[static_cast<std::size_t>(r)]
                                 [static_cast<std::size_t>(k)];
          if (tangent_row.entries.empty()) {
            this->withheld_tangents[r] |= static_cast<char>(1 << k);
            continue;
          }
          if (!has_u) {
            continue;
          }
          // the rows are folded in sequential computations
          // (computeMortarTangentRows): their entries act on the free
          // degrees of freedom only. In parallel computations the folding
          // is achieved at the emission: the essential columns are
          // identified here from the gathered essential degrees of freedom
          auto free_max = real{};
          for (const auto& [g, v] : tangent_row.entries) {
            const auto is_essential_col =
                parallel_mortar ? is_essential_global(g) : is_essential(g);
            if (!is_essential_col) {
              free_max = std::max(free_max, std::abs(v));
            }
          }
          if ((tangent_row.scale > real{}) &&
              (free_max <=
               withheld_tangent_relative_tolerance * tangent_row.scale)) {
            this->withheld_tangents[r] |= static_cast<char>(1 << k);
          }
        }
      }
    }
    // the exposed rows are, per active node in the candidate order: its normal
    // row (the Signorini row of the coupled system, whose multiplier is the
    // normal force), then, for the friction path, the n_tan tangential rows
    // enforcing the vanishing slip since the beginning of the time step for
    // the nodes which stick: the monolithic stick friction rows of R5.03.52,
    // whose multipliers are the tangential constraint forces, see
    // addFrictionContribution and updateFrictionState. The rows of a node are
    // contiguous: the node is one block of the exposed constraint matrix, and
    // the elimination slaves as many degrees of freedom as the node has rows
    // the reduced SOCCP (scope 2) exposes no row: the contact membership and
    // the friction state emerge from the path following of the reduced SOCCP,
    // and the contact action enters the residual as the resolved loads, see
    // addFrictionContribution. The enforcement sees no multiplier row of this
    // constraint
    const auto ip_contact = this->hasInteriorPointContactResolution();
    const auto number_of_tangential_rows = [this, n_tan](const int r) noexcept {
      auto n = 0;
      for (int k = 0; k != n_tan; ++k) {
        n += (this->withheld_tangents[r] & (1 << k)) == 0 ? 1 : 0;
      }
      return n;
    };
    // the groups of rows which define the blocks of the exposed constraint
    // matrix: the node-to-segment rows act on the degrees of freedom of
    // their own node, so that each active node is its own block. The mortar
    // rows are coupled by the dual basis: the row of a node acts on the
    // degrees of freedom of all the nodes of the contact elements containing
    // it, and the elimination strategy requires the blocks to have disjoint
    // degrees of freedom: the active rows sharing a contact element, or
    // sharing a node of the contact boundary, form a single block, found by
    // union-find over the contact elements
    auto row_groups = std::vector<std::vector<int>>{};
    if (this->isMortar() && !ip_contact) {
      auto parent = std::vector<int>(n_rows);
      std::iota(parent.begin(), parent.end(), 0);
      std::function<int(int)> find = [&parent, &find](const int r) -> int {
        return parent[r] == r ? r : parent[r] = find(parent[r]);
      };
      const auto unite = [&parent, &find](const int a, const int b) {
        const auto ra = find(a);
        const auto rb = find(b);
        if (ra != rb) {
          parent[rb] = ra;
        }
      };
      // the rows of a contact element are coupled by the dual basis. A row
      // whose active status is missing carries no coupling: the candidate
      // state may be incomplete, e.g. on the failure path of setRigidBody,
      // where the active set is restored empty while the contact elements
      // are kept
      for (const auto& element : this->mortar_contact_elements) {
        auto first = -1;
        for (const auto r : element.rows) {
          if ((r < 0) ||
              (static_cast<std::size_t>(r) >= this->active_rows.size()) ||
              (!this->active_rows[r])) {
            continue;
          }
          if (first < 0) {
            first = r;
            continue;
          }
          unite(first, r);
        }
      }
      // the rows of the contact elements sharing a node act on the degrees
      // of freedom of this node: they are coupled as well
      for (std::size_t k = 0; k != this->row_mortar_elements.size(); ++k) {
        const auto& elements_of_k = this->row_mortar_elements[k];
        if (elements_of_k.size() < 2) {
          continue;
        }
        const auto e_ref = elements_of_k[0].first;
        for (std::size_t m = 1; m != elements_of_k.size(); ++m) {
          const auto e = elements_of_k[m].first;
          for (const auto r : this->mortar_contact_elements[e].rows) {
            if ((r >= 0) &&
                (static_cast<std::size_t>(r) < this->active_rows.size()) &&
                this->active_rows[r]) {
              const auto r_ref = this->mortar_contact_elements[e_ref].rows[0];
              if ((r_ref >= 0) &&
                  (static_cast<std::size_t>(r_ref) < parent.size())) {
                unite(r, r_ref);
              }
            }
          }
        }
      }
      // the groups are ordered by their first row, the rows of a group in the
      // candidate order
      auto group_ids = std::map<int, std::size_t>{};
      for (int r = 0; r != n_rows; ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto root = find(r);
        const auto it = group_ids.find(root);
        if (it == group_ids.end()) {
          group_ids.emplace(root, row_groups.size());
          row_groups.emplace_back();
        }
        row_groups[group_ids.find(root)->second].push_back(r);
      }
    } else {
      for (int r = 0; r != n_rows; ++r) {
        if ((!this->active_rows[r]) || ip_contact) {
          continue;
        }
        row_groups.push_back({r});
      }
    }
    // a row is emitted as a global row if it has a free column owned by
    // another process: its remote essential columns are folded into the
    // right-hand side and do not force the row to be global. In sequential
    // computations and under the node-to-segment discretization, no row is
    // global
    const auto row_has_remote_free_column =
        [this, &is_essential_global](const int r) noexcept {
          for (const auto& [g, v] :
               this->row_full_entries[static_cast<std::size_t>(r)]) {
            if ((v != real{}) && (!is_essential_global(g)) &&
                (!this->isLocalMortarDof(g))) {
              return true;
            }
          }
          return false;
        };
    // same test for the integrated tangential rows of the mortar
    // discretization: their entries are keyed by the global true degree of
    // freedom of the degrees of freedom they act on, see
    // computeMortarTangentRows. The rows are only available for the active
    // sticking rows, which are the only ones classified here
    const auto tangent_row_has_remote_free_column = [this, &mortar_tangent_rows,
                                                     &is_essential_global](
                                                        const int r,
                                                        const int k) noexcept {
      for (const auto& [g, v] : mortar_tangent_rows[static_cast<std::size_t>(r)]
                                                   [static_cast<std::size_t>(k)]
                                                       .entries) {
        if ((v != real{}) && (!is_essential_global(g)) &&
            (!this->isLocalMortarDof(g))) {
          return true;
        }
      }
      return false;
    };
    auto n_total = 0;
    auto n_global = 0;
    for (const auto& group : row_groups) {
      for (const auto r : group) {
        if (!normal_withheld[r]) {
          if (parallel_mortar && row_has_remote_free_column(r)) {
            ++n_global;
          } else {
            ++n_total;
          }
        }
        if (has_state && (this->sticking_rows[r] != 0)) {
          // the tangential rows of a parallel mortar computation are split
          // into processor-local and global rows as the normal rows, see
          // tangent_row_has_remote_free_column
          for (int k = 0; k != n_tan; ++k) {
            if ((this->withheld_tangents[r] & (1 << k)) != 0) {
              continue;
            }
            if (parallel_mortar && tangent_row_has_remote_free_column(r, k)) {
              ++n_global;
            } else {
              ++n_total;
            }
          }
        }
      }
    }
    this->constraint_matrix =
        std::make_unique<mfem::SparseMatrix>(n_total, width);
    this->constraint_rhs.SetSize(n_total);
    if (parallel_mortar) {
      // the global rows are emitted only if there is at least one: a null
      // optional reference tells the enforcement that this process emits no
      // global row, see AbstractConstraint::getGlobalRows
      this->global_rows =
          (n_global != 0)
              ? std::make_unique<mfem::SparseMatrix>(
                    n_global, static_cast<int>(this->true_dof_end_local))
              : nullptr;
      this->global_rhs.SetSize(n_global);
      this->exposed_global_rows.assign(n_rows, -1);
      this->global_row_folds.assign(n_global, real{});
      this->global_row_candidates.assign(n_global, -1);
    }
    this->row_starts.DeleteAll();
    this->row_starts.Append(0);
    this->exposed_normal_rows.assign(n_rows, -1);
    this->exposed_tangential_rows.assign(n_rows, -1);
    this->exposed_tangent_row_ids.assign(
        static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_tan), -1);
    this->exposed_candidate_rows.resize(n_total);
    this->mortar_tangent_rhs.assign(n_total, real{});
    this->exposed_row_folds.assign(n_total, real{});
    auto new_row = 0;
    auto new_global_row = 0;
    for (const auto& group : row_groups) {
      for (const auto r : group) {
        // the normal row: the candidate row itself, folded into the
        // right-hand side: the constraint reads
        // row_free . u_free = rhs - row_ess . u_ess, the displacement of the
        // essential degrees of freedom being imposed by the Dirichlet
        // boundary conditions and the contact force on an essential degree of
        // freedom being the boundary reaction, see
        // notifyEssentialContactDofs
        if (!normal_withheld[r]) {
          auto fold = real{};
          if (parallel_mortar) {
            // the full row is read from row_full_entries: the columns acting
            // on the essential degrees of freedom, local or remote, are
            // folded into the right-hand side, the others are emitted. The
            // row is a global row if it has a free column owned by another
            // process: its columns are then numbered in the global true
            // degree of freedom numbering, see AbstractConstraint::getGlobalRows
            const auto is_global = row_has_remote_free_column(r);
            if (is_global) {
              for (const auto& [g, v] :
                   this->row_full_entries[static_cast<std::size_t>(r)]) {
                if (has_u && is_essential_global(g)) {
                  fold += v * essential_value(g);
                  continue;
                }
                if (v != real{}) {
                  this->global_rows->Add(new_global_row, g, v);
                }
              }
              this->exposed_global_rows[r] = new_global_row;
              this->global_row_folds[new_global_row] = fold;
              this->global_row_candidates[new_global_row] = r;
              // the right-hand side of the global row: the weighted gap of
              // the row minus its action on the essential degrees of freedom
              // at the last estimate of the unknowns, as for the
              // processor-local rows, see fillExposedRHS
              this->global_rhs[new_global_row] =
                  this->row_gaps[static_cast<std::size_t>(r)] - fold;
              ++new_global_row;
            } else {
              for (const auto& [g, v] :
                   this->row_full_entries[static_cast<std::size_t>(r)]) {
                if (has_u && is_essential_global(g)) {
                  fold += v * essential_value(g);
                  continue;
                }
                if ((v != real{}) && this->isLocalMortarDof(g)) {
                  this->constraint_matrix->Add(
                      new_row,
                      static_cast<int>(g - this->true_dof_offset_local), v);
                }
              }
              this->exposed_normal_rows[r] = new_row;
              this->exposed_candidate_rows[new_row] = r;
              this->exposed_row_folds[new_row] = fold;
              ++new_row;
            }
          } else {
            for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
              const auto col = this->candidate_matrix->GetRowColumns(r)[j];
              const auto entry = this->candidate_matrix->GetRowEntries(r)[j];
              if (has_u && is_essential(col)) {
                fold += entry * this->last_contact_u[col];
                continue;
              }
              this->constraint_matrix->Add(new_row, col, entry);
            }
            this->exposed_normal_rows[r] = new_row;
            this->exposed_candidate_rows[new_row] = r;
            this->exposed_row_folds[new_row] = fold;
            ++new_row;
          }
        }
        // the tangential rows: t_k . u = t_k . u_ref, the right-hand side
        // being filled by fillExposedRHS: the columns acting on the essential
        // degrees of freedom are folded as for the normal rows. The directions
        // acting wholly on them are withheld, see the computation of
        // withheld_tangents. Under the mortar discretization, the rows are the
        // integrated rows computed by computeMortarTangentRows: their entries
        // are already computed, and their right-hand side is folded into the
        // essential degrees of freedom by computeMortarTangentRows in
        // sequential computations and here in parallel computations, where
        // the essential degrees of freedom are gathered
        if (has_state && (this->sticking_rows[r] != 0) &&
            (number_of_tangential_rows(r) != 0)) {
          if (integrated_tangents) {
            if (parallel_mortar) {
              // the entries of the rows are keyed by the global true degree
              // of freedom numbering, see computeMortarTangentRows. The
              // columns acting on the essential degrees of freedom, gathered
              // from the processes owning them, are folded into the
              // right-hand side. The rows acting on the degrees of freedom
              // of this process only are processor-local rows; the others
              // are emitted as global rows. The multipliers of the global
              // tangential rows are not read by the friction state, which
              // reads the multipliers of the processor-local rows only, see
              // issue #640: for a contact normal constant over the contact
              // elements the biorthogonality condition collapses the rows to
              // the degrees of freedom of their own node, so the rows of a
              // flat contact patch remain processor-local
              auto first_local = -1;
              for (int k = 0; k != n_tan; ++k) {
                if ((this->withheld_tangents[r] & (1 << k)) != 0) {
                  continue;
                }
                const auto& tangent_row =
                    mortar_tangent_rows[static_cast<std::size_t>(r)]
                                       [static_cast<std::size_t>(k)];
                const auto id = static_cast<std::size_t>(r) *
                                    static_cast<std::size_t>(n_tan) +
                                static_cast<std::size_t>(k);
                auto fold = real{};
                if (tangent_row_has_remote_free_column(r, k)) {
                  for (const auto& [g, v] : tangent_row.entries) {
                    if (has_u && is_essential_global(g)) {
                      fold += v * essential_value(g);
                      continue;
                    }
                    this->global_rows->Add(new_global_row, g, v);
                  }
                  this->exposed_tangent_row_ids[id] = -1;
                  this->global_row_folds[new_global_row] = fold;
                  this->global_row_candidates[new_global_row] = r;
                  // the right-hand side of the global row: the weighted
                  // tangential displacement at the beginning of the time
                  // step minus its action on the essential degrees of
                  // freedom at the last estimate of the unknowns, as for
                  // the processor-local rows
                  this->global_rhs[new_global_row] = tangent_row.rhs - fold;
                  ++new_global_row;
                } else {
                  for (const auto& [g, v] : tangent_row.entries) {
                    if (has_u && is_essential_global(g)) {
                      fold += v * essential_value(g);
                      continue;
                    }
                    this->constraint_matrix->Add(
                        new_row,
                        static_cast<int>(g - this->true_dof_offset_local), v);
                  }
                  if (first_local < 0) {
                    first_local = new_row;
                  }
                  this->mortar_tangent_rhs[new_row] = tangent_row.rhs - fold;
                  this->exposed_candidate_rows[new_row] = r;
                  this->exposed_tangent_row_ids[id] = new_row;
                  ++new_row;
                }
              }
              this->exposed_tangential_rows[r] = first_local;
            } else {
              this->exposed_tangential_rows[r] = new_row;
              for (int k = 0; k != n_tan; ++k) {
                const auto row = this->getExposedTangentRow(r, k);
                if (row < 0) {
                  continue;
                }
                for (const auto& [col, v] : mortar_tangent_rows[r][k].entries) {
                  this->constraint_matrix->Add(row, col, v);
                }
                this->mortar_tangent_rhs[row] = mortar_tangent_rows[r][k].rhs;
                this->exposed_candidate_rows[row] = r;
              }
              new_row += number_of_tangential_rows(r);
            }
          } else {
            mfem::Vector t1(this->mesh_dimension),
                t2(this->mesh_dimension);
            computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1,
                                t2);
            this->exposed_tangential_rows[r] = new_row;
            for (int k = 0; k != n_tan; ++k) {
              const auto row = this->getExposedTangentRow(r, k);
              if (row < 0) {
                continue;
              }
              const auto& t = (k == 0) ? t1 : t2;
              auto fold = real{};
              for (int d = 0; d != this->mesh_dimension; ++d) {
                // the components of the tangent which are only round-off errors
                // are dropped, as for the normals, see buildCandidateRows
                if (std::abs(t[d]) > discarded_component_tolerance) {
                  const auto col = this->row_dofs[r][d];
                  const auto entry = this->row_scales[r] * t[d];
                  if (has_u && is_essential(col)) {
                    fold += entry * this->last_contact_u[col];
                    continue;
                  }
                  this->constraint_matrix->Add(row, col, entry);
                }
              }
              this->exposed_row_folds[row] = fold;
              this->exposed_candidate_rows[row] = r;
            }
            new_row += number_of_tangential_rows(r);
          }
        }
      }
      // each group of rows defines a block of the exposed constraint matrix
      this->row_starts.Append(new_row);
    }
    this->constraint_matrix->Finalize();
    if (parallel_mortar && (this->global_rows != nullptr)) {
      // the right-hand sides of the global rows were filled at their
      // emission, see above
      this->global_rows->Finalize();
    }
    this->are_exposed_data_outdated = false;
    // the directions of the slips are not settled any more when a status or the
    // contact membership changes, see updateFrictionState
    this->augmentation_factor = real{1};
    this->fillExposedRHS();
  }  // end of rebuildExposedData

  void RigidBodyUnilateralContact::revert() {
    // the active set, the row gaps and the cached time computed during the
    // discarded resolution are dropped: updateActiveSet is monotone and would
    // otherwise carry the rows activated by an overshoot into the retry. The
    // active set of the beginning of the time step is restored, as the
    // structure may not be in equilibrium without the contact. The row gaps
    // are recomputed by updateConstraintValue during the next resolution, see
    // the H3 audit finding. The last estimate of the unknowns, which drives
    // the folding of the exposed rows, is dropped as well: the retry starts
    // from a fresh estimate, see initializeActiveSet and updateActiveSet
    this->last_contact_u.SetSize(0);
    this->active_rows = this->saved_active_rows;
    for (auto& g : this->row_gaps) {
      g = 0.0;
    }
    this->current_time = 0.0;
    // the friction state is step-scoped as well: the semi-multipliers, the
    // stick states and the slip directions of the discarded resolution are
    // replaced by the ones saved by the last accepted time step, so that the
    // retry warm-starts the friction from a converged state, as the active
    // set is restored. The saved state is empty until the first update: the
    // current state is then kept and initializeFrictionState re-initializes
    // it at the beginning of the next resolution. The iteration counter and
    // the acceleration are reset here and by initializeFrictionState
    if (!this->saved_sticking_rows.empty()) {
      this->row_semi_multipliers = this->saved_row_semi_multipliers;
      this->sticking_rows = this->saved_sticking_rows;
      this->row_slip_directions = this->saved_row_slip_directions;
    }
    // the interior point state is restored the same way: the cone radii and
    // the friction forces of the beginning of the time step, the forces
    // re-interiorized against the restored radii, and the barrier
    // parameter: zero restores the not-started state, when no node carried
    // friction
    if ((this->hasInteriorPointFriction()) &&
        (this->saved_ipf_cone_radii.Size() != 0)) {
      Context ctx{};
      // the restoration cannot fail here: the saved radii are non empty only
      // after the first `initializeFrictionState`, which configures the
      // component. `revert` is context-free and void, so a failure would have
      // no caller to report to: the discarded results are deliberate
      std::ignore = this->ipf.setConeRadii(ctx, this->saved_ipf_cone_radii);
      if (this->saved_ipf_friction_forces.Size() ==
          this->ipf_friction_forces.Size()) {
        this->ipf_friction_forces = this->saved_ipf_friction_forces;
      }
      this->ipf.interiorizeForces(this->ipf_friction_forces);
      std::ignore = this->ipf.setBarrierParameter(ctx, this->saved_ipf_barrier);
    }
    // the forces resolved during the discarded resolution are replaced by the
    // ones of the beginning of the time step, see computeContactReaction
    this->ip_contact_normal_forces = this->saved_ip_contact_normal_forces;
    this->ip_contact_friction_forces = this->saved_ip_contact_friction_forces;
    this->al_outer_iteration = 0;
    if (this->acceleration) {
      this->acceleration->reset();
    }
    this->rebuildExposedData();
  }  // end of revert

  void RigidBodyUnilateralContact::update() {
    this->saved_active_rows = this->active_rows;
    this->saved_row_semi_multipliers = this->row_semi_multipliers;
    this->saved_sticking_rows = this->sticking_rows;
    this->saved_row_slip_directions = this->row_slip_directions;
    // the interior point state of the beginning of the time step
    this->saved_ipf_friction_forces = this->ipf_friction_forces;
    this->saved_ipf_cone_radii = this->ipf_cone_radii;
    this->saved_ipf_barrier = this->ipf.barrierParameter();
    this->saved_ip_contact_normal_forces = this->ip_contact_normal_forces;
    this->saved_ip_contact_friction_forces = this->ip_contact_friction_forces;
    this->saved_row_backward_slips = this->row_backward_slips;
  }  // end of update

  int RigidBodyUnilateralContact::getExposedTangentRow(
      const int r, const int k) const noexcept {
#ifdef MFEM_USE_MPI
    const auto parallel_mortar =
        (this->comm != MPI_COMM_NULL) && this->isMortar();
#else
    const auto parallel_mortar = false;
#endif /* MFEM_USE_MPI */
    if (parallel_mortar) {
      // in parallel computations, the tangential rows whose columns span
      // several processes are emitted as global rows, which have no
      // processor-local row index, see rebuildExposedData and issue #640
      const auto id = static_cast<std::size_t>(r) *
                          static_cast<std::size_t>(this->mesh_dimension - 1) +
                      static_cast<std::size_t>(k);
      return (id < this->exposed_tangent_row_ids.size())
                 ? this->exposed_tangent_row_ids[id]
                 : -1;
    }
    const auto first = this->exposed_tangential_rows[r];
    if ((first < 0) || ((this->withheld_tangents[r] & (1 << k)) != 0)) {
      return -1;
    }
    // the second direction comes first if the first one is withheld
    return ((k == 1) && ((this->withheld_tangents[r] & 1) == 0)) ? first + 1
                                                                 : first;
  }  // end of getExposedTangentRow

  void RigidBodyUnilateralContact::fillExposedRHS() noexcept {
    // the right-hand side of each exposed row: the scaled gap for the normal
    // rows, the scaled tangential reference displacement t_k . u_ref for the
    // tangential rows (the vanishing slip since the beginning of the time
    // step), see rebuildExposedData. The action of the row on the essential
    // degrees of freedom at the last estimate of the unknowns is subtracted:
    // the exposed rows act on the free degrees of freedom only, the
    // constraint reading row_free . u_free = rhs - row_ess . u_ess
    const auto n_tan = this->mesh_dimension - 1;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      const auto exposed = this->exposed_normal_rows[r];
      if ((exposed >= 0) && (exposed < this->constraint_rhs.Size())) {
        this->constraint_rhs[exposed] =
            this->row_gaps[r] - this->exposed_row_folds[exposed];
      }
      if (this->exposed_tangential_rows[r] >= 0) {
        // the right-hand side of the integrated tangential rows of the mortar
        // discretization is the weighted tangential displacement at the
        // beginning of the time step, folded into the right-hand side, see
        // computeMortarTangentRows: it was computed by rebuildExposedData
        const auto integrated =
            this->isMortar() && this->hasFriction() &&
            !this->hasInteriorPointFriction() &&
            (this->sticking_rows.size() ==
             static_cast<std::size_t>(this->candidate_matrix->Height())) &&
            (this->row_reference_displacements.size() ==
             static_cast<std::size_t>(this->candidate_matrix->Height()));
        mfem::Vector t1(this->mesh_dimension), t2(this->mesh_dimension);
        computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
        for (int k = 0; k != n_tan; ++k) {
          const auto row = this->getExposedTangentRow(r, k);
          if ((row < 0) || (row >= this->constraint_rhs.Size())) {
            continue;
          }
          if (integrated) {
            this->constraint_rhs[row] = this->mortar_tangent_rhs[row];
            continue;
          }
          const auto& t = (k == 0) ? t1 : t2;
          auto rhs = real{};
          for (int d = 0; d != this->mesh_dimension; ++d) {
            rhs += t[d] * (this->row_reference_displacements[r][d] +
                           this->row_body_displacements[r][d]);
          }
          this->constraint_rhs[row] =
              this->row_scales[r] * rhs - this->exposed_row_folds[row];
        }
      }
    }
  }  // end of fillExposedRHS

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

  bool RigidBodyUnilateralContact::hasFriction() const noexcept {
    return !this->friction_model.empty();
  }  // end of RigidBodyUnilateralContact::hasFriction

  const std::string& RigidBodyUnilateralContact::getFrictionMethod()
      const noexcept {
    return this->friction_method;
  }  // end of RigidBodyUnilateralContact::getFrictionMethod

  OptionalReference<const mfem::SparseMatrix>
  RigidBodyUnilateralContact::getCandidateConstraintMatrix() const noexcept {
    return this->candidate_matrix.get();
  }  // end of getCandidateConstraintMatrix

  void RigidBodyUnilateralContact::updateRowBodyDisplacements(
      const mfem::Vector& u) {
    // displacement during the time step of the material point of the rigid
    // body located at the node: the slip is relative to the body, and a node
    // which sticks follows it. The position is the one used to measure the
    // gap
    if ((!this->hasFriction()) || (!this->rigid_body.has_value())) {
      return;
    }
    const auto n_rows = this->candidate_matrix->Height();
    const auto moves = this->rigid_body->hasMotion();
    this->row_body_displacements.resize(n_rows);
    this->body_displacement_change = real{};
    for (int r = 0; r != n_rows; ++r) {
      auto& db = this->row_body_displacements[r];
      if (db.Size() != this->mesh_dimension) {
        db.SetSize(this->mesh_dimension);
        db = 0.0;
      }
      const auto previous = db;
      db = 0.0;
      if (!moves) {
        continue;
      }
      auto x = this->row_coordinates[r];
      if (!this->small_strain) {
        for (int d = 0; d != this->mesh_dimension; ++d) {
          x[d] += u[this->row_dofs[r][d]];
        }
      }
      // the trajectory of the material point is integrated backward from the end
      // of the time step (fourth order Runge-Kutta scheme): a single step of the
      // implicit Euler scheme moves the sticking nodes towards the axis of a
      // body which turns
      const auto dt = this->time_increment;
      auto integrate = [&](auto x1) {
        const auto t1 = this->current_time;
        const auto k1 = this->rigid_body->velocity(x1, t1);
        const auto k2 = this->rigid_body->velocity(
            decltype(x1)(x1 - (dt / 2) * k1), t1 - dt / 2);
        const auto k3 = this->rigid_body->velocity(
            decltype(x1)(x1 - (dt / 2) * k2), t1 - dt / 2);
        const auto k4 =
            this->rigid_body->velocity(decltype(x1)(x1 - dt * k3), t1 - dt);
        for (int d = 0; d != this->mesh_dimension; ++d) {
          db[d] = (dt / 6) * (k1[d] + 2 * k2[d] + 2 * k3[d] + k4[d]);
        }
      };
      if (this->mesh_dimension == 2) {
        integrate(tfel::math::makeTVector2D(x[0], x[1]));
      } else {
        integrate(tfel::math::makeTVector3D(x[0], x[1], x[2]));
      }
      if (this->active_rows[r]) {
        for (int d = 0; d != this->mesh_dimension; ++d) {
          this->body_displacement_change = std::max(
              this->body_displacement_change, std::abs(db[d] - previous[d]));
        }
      }
    }
  }  // end of RigidBodyUnilateralContact::updateRowBodyDisplacements

  mfem::Vector RigidBodyUnilateralContact::computeSlip(
      int r, const mfem::Vector& u) const {
    // the slip is the tangential component, with respect to the contact
    // normal at the deformed position of the node, of the displacement since
    // the beginning of the time step relative to the rigid body, see the
    // class documentation and the incremental formulation of the Coulomb law,
    // R5.03.52
    auto s = mfem::Vector(this->mesh_dimension);
    const auto& dofs = this->row_dofs[r];
    const auto& u_ref = this->row_reference_displacements[r];
    const auto& db = this->row_body_displacements[r];
    const auto& n_r = this->row_normals[r];
    auto sn = real{};
    for (int d = 0; d != this->mesh_dimension; ++d) {
      s[d] = u[dofs[d]] - u_ref[d] - db[d];
      sn += s[d] * n_r[d];
    }
    // s <- s - (s . n_r) n_r: the normal component is removed, the contact
    // normal being unit
    for (int d = 0; d != this->mesh_dimension; ++d) {
      s[d] -= sn * n_r[d];
    }
    return s;
  }  // end of RigidBodyUnilateralContact::computeSlip

  real RigidBodyUnilateralContact::computeSlipDirection(
      int r,
      const mfem::Vector& u,
      mfem::Vector& tau,
      mfem::Vector& discarded) const {
    // the semi-multiplier is projected onto the current tangent plane, so that
    // the friction force has no normal component when the contact normal
    // rotates during the internal solve
    const auto& n_r = this->row_normals[r];
    auto lambda = this->row_semi_multipliers[r];
    lambda.Add(-(lambda * n_r), n_r);
    auto s = this->computeSlip(r, u);
    // the part of the slip which is opposite to the semi-multiplier is
    // discarded: a node which moves backward has to stick, which is decided by
    // updateFrictionState. Reversing the direction of the force during the
    // internal solve would make it discontinuous, and in two dimensions the
    // Newton iteration would alternate between two opposite loads. At the
    // solution, the slip and the semi-multiplier have the same direction and
    // nothing is discarded
    discarded.SetSize(this->mesh_dimension);
    discarded = 0.0;
    const auto l2 = lambda * lambda;
    if (l2 > real{}) {
      const auto a = (s * lambda) / l2;
      if (a < real{}) {
        s.Add(-a, lambda);
        discarded.Add(1 / std::sqrt(l2), lambda);
      }
    }
    tau = lambda;
    tau.Add(this->augmentation_factor * this->row_augmentations[r], s);
    const auto h_norm = tau.Norml2();
    if (h_norm > real{}) {
      tau *= 1.0 / h_norm;
    }
    return h_norm;
  }  // end of RigidBodyUnilateralContact::computeSlipDirection

  bool RigidBodyUnilateralContact::initializeActiveSet(
      Context& ctx, const mfem::Vector& u0) noexcept {
    // the last estimate of the unknowns drives the folding of the exposed
    // rows into their right-hand side, see rebuildExposedData
    this->last_contact_u = u0;
    try {
      // nothing is done for the usual time steps, which start from the active
      // set of the previous one
      auto is_empty =
          std::none_of(this->active_rows.begin(), this->active_rows.end(),
                       [](const char v) { return v != 0; });
      auto umax = u0.Size() != 0 ? static_cast<real>(u0.Normlinf()) : real{};
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        is_empty = isTrueOnAllProcesses(this->comm, is_empty);
        MPI_Allreduce(MPI_IN_PLACE, &umax, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_MAX, this->comm);
      }
#endif /* MFEM_USE_MPI */
      // the nodes which touch the body are activated even if the structure is
      // at rest: it may be held by the contact only, e.g. an object which lies
      // on the body and is loaded by forces, and the matrix of the first
      // internal solve would be singular without any contact row
      if ((!is_empty) || (!this->rigid_body.has_value())) {
        return true;
      }
      // the rows and their gaps have just been evaluated for `u0`, see
      // NonLinearEvolutionProblemImplementationBase::setup
      this->gap_work.SetSize(this->candidate_matrix->Height());
#ifdef MFEM_USE_MPI
      if ((this->comm != MPI_COMM_NULL) && this->isMortar()) {
        // the candidate matrix holds the local columns only: the action of
        // the full rows is read from row_full_entries and the gathered
        // estimate, see computeMortarRowActions. The estimate is gathered
        // first, see syncMortarRemoteData
        if (!this->syncMortarRemoteData(ctx, u0)) {
          return false;
        }
        this->computeMortarRowActions(u0, this->gap_work);
      } else {
        this->candidate_matrix->Mult(u0, this->gap_work);
      }
#else
      this->candidate_matrix->Mult(u0, this->gap_work);
#endif /* MFEM_USE_MPI */
      auto changed = false;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto gap =
            (this->row_gaps[r] - this->gap_work[r]) / this->row_scales[r];
        auto position = real{};
        for (int d = 0; d != this->mesh_dimension; ++d) {
          position = std::max(position, std::abs(this->row_coordinates[r][d] +
                                                 u0[this->row_dofs[r][d]]));
        }
        // a row which acts on an essential degree of freedom is refused by the
        // enforcement: it is only activated if the node penetrates the body
        const auto& essential_dofs = this->contact_essential_dofs;
        const auto* const columns = this->candidate_matrix->GetRowColumns(r);
        if (std::any_of(columns, columns + this->candidate_matrix->RowSize(r),
                        [&essential_dofs](const int c) {
                          return std::find(essential_dofs.begin(),
                                           essential_dofs.end(),
                                           c) != essential_dofs.end();
                        })) {
          continue;
        }
        // the tolerance is the distance accepted by `updateActiveSet` for the
        // nodes in contact, and not its activation tolerance: the nodes of a
        // converged solution which carry a load are not closer to the body
        if (gap <= std::max(stagnation_tolerance * umax,
                            stagnation_position_tolerance * position)) {
          this->active_rows[r] = 1;
          changed = true;
        }
      }
      // the rebuild of the exposed data is a collective operation in parallel
      // computations of the mortar discretization, the remote essential
      // degrees of freedom being gathered, see rebuildExposedData: the
      // activation must therefore be decided on all the processes, else the
      // processes which activate a row would skip the collective of the others
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        changed = isTrueOnAnyProcess(this->comm, changed);
      }
#endif /* MFEM_USE_MPI */
      if (changed) {
        this->rebuildExposedData();
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::initializeActiveSet

  bool RigidBodyUnilateralContact::initializeFrictionState(
      Context& ctx, const mfem::Vector& u0) noexcept {
    try {
      // the interior point resolution of the Coulomb friction law: the
      // component is configured and the
      // friction state is reset: the friction forces start at the center of
      // their balls, the schedule starting at the first active-set iteration,
      // when the radii are read from the normal forces, see
      // updateFrictionState. Until then, the radii are infinite: the nodes in
      // contact stick. Without friction, a structure which is only held by it
      // would be free during the first resolution. The reference displacements
      // of the slip are set by the common initialization below
      if (this->friction_method == "InteriorPoint") {
        if (!this->ipf.configure(ctx, this->mesh_dimension - 1,
                                 this->interior_point_parameters)) {
          return false;
        }
        const auto n_rows_ = this->candidate_matrix->Height();
        this->ipf_friction_forces.SetSize(n_rows_ * (this->mesh_dimension - 1));
        this->ipf_friction_forces = 0.0;
        this->ipf_cone_radii.SetSize(n_rows_);
        this->ipf_cone_radii = std::numeric_limits<real>::infinity();
        if (!this->ipf.setConeRadii(ctx, this->ipf_cone_radii)) {
          return false;
        }
        this->last_ipm_update_set.clear();
      }
      // the reduced SOCCP (scope 2) re-resolves the contact state at each
      // Newton iterate of the resolution: the resolved forces of the
      // previous resolution are dropped, so that no stale contact load
      // enters the residual before the first resolve
      if (this->friction_method == "InteriorPointContact") {
        const auto n_rows_ = this->candidate_matrix->Height();
        this->ip_contact_normal_forces.SetSize(n_rows_);
        this->ip_contact_normal_forces = 0.0;
        this->ip_contact_friction_forces.SetSize(n_rows_ *
                                                 (this->mesh_dimension - 1));
        this->ip_contact_friction_forces = 0.0;
        this->ip_contact_gaps.SetSize(n_rows_);
        this->ip_contact_gaps = 0.0;
        this->ip_contact_slips.assign(n_rows_, mfem::Vector{});
        this->ip_contact_stiffness = real{};
        this->ip_contact_largest_force = real{};
        this->ip_contact_complementarity = real{};
      }
      // the friction state is not initialized when the rigid body is not
      // defined: the candidate rows are then empty
      const auto n_rows = this->candidate_matrix->Height();
      this->row_reference_displacements.resize(n_rows);
      this->row_semi_multipliers.resize(n_rows);
      this->row_slip_directions.resize(n_rows);
      // the statuses of the nodes in contact are kept, as their
      // semi-multipliers: the prediction of the unknowns has been computed with
      // them, and resetting them would discard the equilibrium it found when a
      // load is held after a slip
      this->sticking_rows.resize(n_rows, 1);
      // the slip of the time step is not known yet: the directions of the
      // friction forces are frozen during the first internal solve
      this->row_augmentations.assign(n_rows, real{});
      this->augmentation_factor = real{1};
      this->released_rows.assign(n_rows, 0);
      this->updateRowBodyDisplacements(u0);
      for (int r = 0; r != n_rows; ++r) {
        this->row_reference_displacements[r].SetSize(this->mesh_dimension);
        // mfem::Vector::SetSize does not initialize the new entries: a fresh
        // row is zeroed, so that it never reads garbage semi-multipliers
        const auto fresh =
            this->row_semi_multipliers[r].Size() != this->mesh_dimension;
        this->row_semi_multipliers[r].SetSize(this->mesh_dimension);
        if (fresh) {
          this->row_semi_multipliers[r] = 0.0;
        }
        // the previous resolution has been accepted with the directions of its
        // last internal solve, and not with the ones extrapolated by the
        // acceleration, with which the structure would not be in equilibrium
        if ((!fresh) && (this->sticking_rows[r] == 0) &&
            (this->row_slip_directions[r].Size() == this->mesh_dimension) &&
            (this->row_slip_directions[r].Norml2() > real{})) {
          this->row_semi_multipliers[r] = this->row_slip_directions[r];
        }
        this->row_slip_directions[r].SetSize(this->mesh_dimension);
        this->row_slip_directions[r] = 0.0;
        const auto& dofs = this->row_dofs[r];
        for (int d = 0; d != this->mesh_dimension; ++d) {
          this->row_reference_displacements[r][d] = u0[dofs[d]];
        }
        // the backward slip of the previous time step, which was too small to be
        // significant, is added to the one of this time step
        if (this->active_rows[r] && (this->sticking_rows[r] == 0) &&
            (r < static_cast<int>(this->saved_row_backward_slips.size()))) {
          this->row_reference_displacements[r] -=
              this->saved_row_backward_slips[r];
        }
        // the semi-multiplier of a node which is not in contact is reset: a
        // node which leaves the contact and comes back has no friction
        // history. The semi-multipliers of the nodes which are in contact are
        // kept, as a good initial guess of the friction state of the new time
        // step, like the multipliers of the constraints enforced by Lagrange
        // multipliers
        if (!this->active_rows[r]) {
          this->row_semi_multipliers[r] = 0.0;
          this->sticking_rows[r] = 1;
        }
      }
      // the outer iteration counter and the fixed-point acceleration history
      // are reset at the beginning of the resolution: the outer iteration of
      // the augmented Lagrangian friction method is restarted from the warm
      // started semi-multipliers
      this->al_outer_iteration = 0;
      if (this->acceleration) {
        this->acceleration->reset();
      }
      // the exposed data are rebuilt with the fresh reference displacements
      // and the reset statuses: the tangential rows of the active nodes which
      // stick enforce the vanishing slip since the beginning of the time
      // step, see rebuildExposedData. The solver rebuilds the enforcement
      // data after this initialization, see ConstrainedNewtonSolver::Mult
#ifdef MFEM_USE_MPI
      if ((this->comm != MPI_COMM_NULL) && this->hasFriction()) {
        // the tangential rows rebuilt below interpolate the reference state
        // over the contact elements: the reference and body displacements have
        // just been set, and the reference state of the nodes owned by the
        // other processes is gathered here, see syncMortarReferenceState. This
        // happens before any refresh of the row geometry, hence before the
        // gather done by refreshMortarRowGeometry
        if (!this->syncMortarReferenceState(ctx)) {
          return false;
        }
      }
#endif /* MFEM_USE_MPI */
      this->rebuildExposedData();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::initializeFrictionState

  std::vector<real> RigidBodyUnilateralContact::computeNodeStiffnesses(
      const mfem::Vector& diagonal) const {
    auto essential_dofs = this->contact_essential_dofs;
    std::sort(essential_dofs.begin(), essential_dofs.end());
    auto stiffnesses = std::vector<real>(this->row_dofs.size(), real{});
    auto largest = real{};
    for (std::size_t r = 0; r != stiffnesses.size(); ++r) {
      for (const auto dof : this->row_dofs[r]) {
        // the diagonal terms of the essential degrees of freedom are not
        // stiffnesses
        if ((dof < diagonal.Size()) &&
            (!std::binary_search(essential_dofs.begin(), essential_dofs.end(),
                                 static_cast<size_type>(dof)))) {
          stiffnesses[r] = std::max(stiffnesses[r], std::abs(diagonal[dof]));
        }
      }
      largest = std::max(largest, stiffnesses[r]);
    }
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      MPI_Allreduce(MPI_IN_PLACE, &largest, 1, mfem::MPITypeMap<real>::mpi_type,
                    MPI_MAX, this->comm);
    }
#endif /* MFEM_USE_MPI */
    // the displacement of some nodes is imposed
    for (auto& k : stiffnesses) {
      k = k > real{} ? k : (largest > real{} ? largest : real{1});
    }
    return stiffnesses;
  }  // end of RigidBodyUnilateralContact::computeNodeStiffnesses

  bool RigidBodyUnilateralContact::updateFrictionState(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& forces,
      const mfem::Vector& stiffnesses,
      const real force_tolerance,
      const real slip_tolerance,
      bool& changed,
      real& variation) noexcept {
    try {
      // the friction state modifies the exposed rows when a stick/slip status
      // flips: the tangential rows of the flipping node are exposed or
      // removed, see rebuildExposedData. The normal contact is otherwise not
      // modified: it is the row of the coupled system, and the friction force
      // of a slipping node an external load added to the residual, see
      // addFrictionContribution. `forces` carries the physical forces
      // conjugate to the exposed rows, normal first then tangential, as
      // recovered from the last internal solve
      // the interior point resolution: the cone radii are read from the
      // normal forces, c_i = mu P_i, the nodes whose normal force is not
      // compressive carrying no friction. As long as no node carries friction,
      // the nodes which enter the contact stick during one resolution, as at
      // the beginning of the time step. Afterwards, they carry no friction
      // during this resolution: a node which sticks would support a force which
      // is not bounded, and could be released each time it enters the contact.
      // The schedule starts at the first
      // update, the initial barrier being anchored on the slip scale, then
      // advances at each active-set iteration: the solver drives another
      // internal solve at the new barrier, see updateFrictionStates. The
      // exposed data are not modified: the friction unknowns are not rows
      // of the constraint, see rebuildExposedData
      if (this->hasInteriorPointFriction()) {
        const auto n_rows = this->candidate_matrix->Height();
        if (this->ipf_cone_radii.Size() != n_rows) {
          this->ipf_cone_radii.SetSize(n_rows);
          this->ipf_cone_radii = 0.0;
        }
        const auto mu = this->friction_coefficient;
        for (int r = 0; r != n_rows; ++r) {
          const auto exposed = this->exposed_normal_rows[r];
          real P = 0.0;
          if ((exposed >= 0) && (exposed < forces.Size())) {
            P = forces[exposed];
          }
          this->ipf_cone_radii[r] = mu * std::max(P, real{0.0});
        }
        if (!this->ipf.setConeRadii(ctx, this->ipf_cone_radii)) {
          return false;
        }
        if ((!(this->ipf.barrierParameter() > 0)) &&
            (this->ipf.largestConeRadius() <= 0)) {
          for (int r = 0; r != n_rows; ++r) {
            if ((this->exposed_normal_rows[r] < 0) &&
                (this->released_rows[r] == 0)) {
              this->ipf_cone_radii[r] = std::numeric_limits<real>::infinity();
            }
          }
          if (!this->ipf.setConeRadii(ctx, this->ipf_cone_radii)) {
            return false;
          }
        }
        // the refreshed radii may have shrunk below the carried-over
        // friction forces: the live state is re-interiorized against the
        // new balls, the barrier law being singular outside them. The
        // projection is the motion of the friction state of this update:
        // it is reported as the variation (its squared norm), as the
        // augmented Lagrangian path reports the variation of the directions
        // of its semi-multipliers, so that the solver drives another
        // internal solve until the projected state is the one of the last
        // solve
        this->ipf_friction_forces_work.SetSize(
            this->ipf_friction_forces.Size());
        this->ipf_friction_forces_work = this->ipf_friction_forces;
        this->ipf.interiorizeForces(this->ipf_friction_forces);
        this->ipf_friction_forces_work -= this->ipf_friction_forces;
        variation = this->ipf_friction_forces_work.Norml2() *
                    this->ipf_friction_forces_work.Norml2();
        // the computation of the stiffnesses is collective
        const auto node_stiffnesses = this->computeNodeStiffnesses(stiffnesses);
        if (this->ipf.barrierParameter() == 0.0) {
          auto stiffness = real{};
          real slip_scale = 0.0;
          for (int r = 0; r != n_rows; ++r) {
            if ((this->active_rows[r]) && (this->ipf_cone_radii[r] > 0.0) &&
                (std::isfinite(this->ipf_cone_radii[r]))) {
              const auto s = this->computeSlip(r, u);
              slip_scale = std::max(slip_scale, s.Norml2());
              stiffness = std::max(stiffness, node_stiffnesses[r]);
            }
          }
          if (!this->ipf.startResolution(ctx, slip_scale,
                                         stiffness > 0 ? stiffness : real{1})) {
            return false;
          }
          if (this->ipf.barrierParameter() > 0) {
            // the friction forces start at the center of their balls. The ones
            // of the sticking nodes, which are not bounded, have been brought
            // back to the boundary, where a force hardly changes with the slip:
            // the friction would not hold the structure
            this->ipf_friction_forces = 0.0;
          }
        } else {
          // the convergence criteria of the solver only monitor the balance of
          // the forces: the barrier equations are checked here. The barrier
          // parameter is reduced once they are roughly satisfied, and the
          // resolution ends once they are satisfied for the smallest one. The
          // error is relative to the largest cone radius: an error on the
          // friction forces smaller than the tolerance on the residual is not
          // significant
          constexpr auto intermediate_tolerance = real{1e-2};
          const auto largest_radius = this->ipf.largestConeRadius();
          const auto final_tolerance =
              largest_radius > 0
                  ? std::clamp(force_tolerance / largest_radius, real{1e-8},
                               intermediate_tolerance)
                  : intermediate_tolerance;
          const auto n_t = static_cast<int>(this->mesh_dimension) - 1;
          mfem::Vector slips(n_rows * n_t);
          slips = 0.0;
          mfem::Vector t1(this->mesh_dimension), t2(this->mesh_dimension);
          for (int r = 0; r != n_rows; ++r) {
            const auto s = this->computeSlip(r, u);
            computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
            for (int k = 0; k != n_t; ++k) {
              slips[r * n_t + k] = s * ((k == 0) ? t1 : t2);
            }
          }
          const auto error =
              this->ipf.barrierError(this->ipf_friction_forces, slips);
          const auto is_last = this->ipf.scheduleDone();
          const auto is_solved =
              error <= (is_last ? final_tolerance : intermediate_tolerance);
          if (is_solved && !is_last) {
            std::ignore = this->ipf.advanceSchedule(ctx);
          }
          if (!(is_solved && is_last)) {
            // another internal solve is required
            variation = std::numeric_limits<real>::max();
          }
        }
        // the friction unknown set of the constraint: when it changes, the
        // enforcement records, built with the previous cone radii, are
        // stale: `changed` drives the rebuild of the constraint data, see
        // ConstrainedNewtonSolver::solveConstrainedProblem
        std::vector<int> current;
        std::size_t n_t = 0;
        if (!this->collectInteriorPointFrictionState(current, n_t)) {
          return false;
        }
        changed = (current != this->last_ipm_update_set);
        this->last_ipm_update_set = std::move(current);
        return true;
      }
      // the friction state of the augmented Lagrangian resolution: the
      // friction state of a contact constraint is indexed by the candidate
      // rows, which are stable when the active set changes, so the state is
      // updated at each active-set iteration, like the contact membership.
      changed = false;
      variation = real{};
      if (!this->hasFriction()) {
        return true;
      }
      // the friction state is not initialized: nothing to update
      if (this->row_semi_multipliers.size() !=
          this->candidate_matrix->Height()) {
        return true;
      }
      const auto mu = this->friction_coefficient;
      const auto n_rows = this->candidate_matrix->Height();
      const auto dim = this->mesh_dimension;
      const auto n_tan = dim - 1;
      // the directions of the friction forces of the slipping nodes, before and
      // after the update, flattened over the candidate rows with a layout
      // stable under active-set changes. The other rows are left to zero: they
      // carry no load, and must not disturb the acceleration
      mfem::Vector al_lambda(n_rows * dim);
      mfem::Vector al_lambda_new(n_rows * dim);
      al_lambda = 0.0;
      al_lambda_new = 0.0;
      auto moved = false;
      // largest difference between the direction of a slip and the one of the
      // friction force used by the last internal solve, or a negative value if
      // no node slips
      auto direction_error = real{-1};
      const auto node_stiffnesses = this->computeNodeStiffnesses(stiffnesses);
      auto bounds = std::vector<real>(n_rows, real{});
      // violation of the Coulomb law by the current statuses, and directions of
      // the friction forces of the nodes which start to slip
      auto violations = std::vector<real>(n_rows, real{});
      auto directions = std::vector<mfem::Vector>(n_rows);
      this->row_backward_slips.resize(n_rows);
      for (auto& slip : this->row_backward_slips) {
        slip.SetSize(dim);
        slip = real{};
      }
      for (int r = 0; r != n_rows; ++r) {
        const auto exposed_n = this->exposed_normal_rows[r];
        if ((!this->active_rows[r]) || (exposed_n < 0) ||
            (exposed_n >= forces.Size())) {
          // open node, or node whose forces are not available: the state is
          // kept
          continue;
        }
        const auto bound = std::max(mu * forces[exposed_n], real{});
        bounds[r] = bound;
        // a slip which balances a force smaller than the tolerance is not
        // significant
        const auto node_slip_tolerance =
            std::max(slip_tolerance, force_tolerance / node_stiffnesses[r]);
        auto& lambda = this->row_semi_multipliers[r];
        if (this->sticking_rows[r] != 0) {
          if (forces[exposed_n] < -force_tolerance) {
            // the node leaves the contact, see releaseTensileRows
            continue;
          }
          // the tangential force is the one of the tangential rows: the slip
          // vanishes. The node slips when this force exceeds the Coulomb bound
          // by more than the tolerance on the residual. The comparison can not
          // be exact: when a load is held after a slip, the force is equal to
          // the bound within the round-off errors and both statuses describe
          // the same solution
          mfem::Vector t1(dim), t2(dim);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          auto traction = mfem::Vector(dim);
          traction = 0.0;
          auto has_tangential_force = false;
          auto imposed_slip = real{};
          const auto s = this->computeSlip(r, u);
          for (int k = 0; k != n_tan; ++k) {
            // the friction force of a withheld direction is the reaction of
            // the Dirichlet boundary condition: it is not known here
            const auto row = this->getExposedTangentRow(r, k);
            if ((row >= 0) && (row < forces.Size())) {
              traction.Add(forces[row], (k == 0) ? t1 : t2);
              has_tangential_force = true;
            } else {
              imposed_slip =
                  std::max(imposed_slip, std::abs(s * ((k == 0) ? t1 : t2)));
            }
          }
          if (imposed_slip > slip_tolerance) {
            // the Dirichlet boundary conditions make the node slip: the
            // friction force has the direction of the whole slip, and not only
            // the one of the reaction in the other direction
            directions[r] = s;
            directions[r] *= 1.0 / s.Norml2();
            violations[r] = imposed_slip * node_stiffnesses[r];
            continue;
          }
          if (!has_tangential_force) {
            continue;
          }
          lambda = traction;
          const auto force = lambda.Norml2();
          if (force > bound + force_tolerance) {
            lambda *= 1.0 / force;
            directions[r] = lambda;
            violations[r] = force - bound;
          } else {
            lambda *= 1.0 / std::max({force, bound,
                                      std::numeric_limits<real>::min()});
          }
          continue;
        }
        // slipping node: it sticks if it moves backward, i.e. against the
        // direction of the slip assumed by the last internal solve
        const auto s = this->computeSlip(r, u);
        const auto s_norm = s.Norml2();
        const auto backward_slip = s * lambda;
        if (backward_slip < -node_slip_tolerance * lambda.Norml2()) {
          violations[r] =
              -backward_slip * node_stiffnesses[r] / lambda.Norml2();
          continue;
        }
        if (backward_slip < real{}) {
          this->row_backward_slips[r] = lambda;
          this->row_backward_slips[r] *= backward_slip / (lambda * lambda);
        }
        auto tau = mfem::Vector(dim);
        auto discarded = mfem::Vector{};
        if (this->computeSlipDirection(r, u, tau, discarded) == real{}) {
          continue;
        }
        for (int d = 0; d != dim; ++d) {
          al_lambda[r * dim + d] = lambda[d];
          al_lambda_new[r * dim + d] = tau[d];
          moved = moved ||
                  (std::abs(tau[d] - lambda[d]) > this->uzawa_tolerance);
        }
        this->row_slip_directions[r] = tau;
        const auto previous = lambda;
        lambda = tau;
        if (s_norm > node_slip_tolerance) {
          auto e = s;
          e *= 1 / s_norm;
          e -= previous;
          direction_error =
              std::max(direction_error, static_cast<real>(e.Norml2()));
        }
      }
      this->selectStatusUpdates(violations, directions);
      for (int r = 0; r != n_rows; ++r) {
        if (!(violations[r] > real{})) {
          continue;
        }
        if (this->sticking_rows[r] != 0) {
          this->row_semi_multipliers[r] = directions[r];
          this->row_slip_directions[r] = directions[r];
          this->sticking_rows[r] = 0;
        } else {
          this->sticking_rows[r] = 1;
        }
        changed = true;
      }
      // the direction of the friction force of a slipping node converges to the
      // one of its slip with the ratio 1 / (1 + rho |s|), and the augmentation
      // parameter rho adds the stiffness mu P rho / |h| to the one of the
      // structure. With rho = K / (2 mu P), where K is the stiffness of the
      // node, the former is at most half of the latter: the internal solves
      // converge whatever the size of the slips, and do not depend on the
      // units. The variation of the force mu P rho |s| e due to an error e on
      // the direction is then K |s| e / 2: a wrong direction is only accepted
      // if the slip is not significant. This value is increased when all the
      // directions of the contact settle
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        MPI_Allreduce(MPI_IN_PLACE, &direction_error, 1,
                      mfem::MPITypeMap<real>::mpi_type, MPI_MAX, this->comm);
      }
#endif /* MFEM_USE_MPI */
      if (direction_error >= real{}) {
        this->augmentation_factor = std::max(
            real{1}, real{0.1} / std::max(direction_error, real{1e-6}));
      }
      for (int r = 0; r != n_rows; ++r) {
        if (bounds[r] > real{}) {
          this->row_augmentations[r] =
              node_stiffnesses[r] / (2 * std::max(bounds[r], force_tolerance));
        }
      }
      // variation of the friction forces. It is measured before the
      // acceleration: far from the solution, the accelerated directions may be
      // close to the ones used by the last internal solve
      for (int r = 0; r != n_rows; ++r) {
        const auto row = this->exposed_normal_rows[r];
        const auto tau = mfem::Vector(al_lambda_new.GetData() + r * dim, dim);
        auto direction = mfem::Vector(dim);
        auto discarded = mfem::Vector{};
        if ((tau.Norml2() > real{}) &&
            (this->computeSlipDirection(r, u, direction, discarded) > real{})) {
          direction -= tau;
          variation +=
              std::pow(std::max(mu * forces[row], real{}) * direction.Norml2(), 2);
        }
      }
      // the extrapolated directions are normalized, and discarded if they are
      // too far from the ones of the last internal solve: the friction force
      // would else be able to push along the slip
      if (this->acceleration && moved && (!changed)) {
        mfem::Vector al_lambda_acc(n_rows * dim);
        // the trigger of the acceleration is compared to the number of iterates
        // recorded in its history, not to the number of outer iterations: the
        // first ones may not move the semi-multipliers, and an empty history
        // would be taken for a vanishing iterate
        ++this->al_outer_iteration;
        this->acceleration->execute(al_lambda, al_lambda_new, al_lambda_acc,
                                    this->al_outer_iteration);
        for (int r = 0; r != n_rows; ++r) {
          auto acc = mfem::Vector(al_lambda_acc.GetData() + r * dim, dim);
          const auto tau = mfem::Vector(al_lambda_new.GetData() + r * dim, dim);
          const auto n = acc.Norml2();
          if ((tau.Norml2() > real{}) && std::isfinite(n) && (n > real{}) &&
              (acc * tau > real{0.9} * n)) {
            this->row_semi_multipliers[r] = acc;
            this->row_semi_multipliers[r] *= 1.0 / n;
          }
        }
      }
      this->are_exposed_data_outdated =
          this->are_exposed_data_outdated || changed;
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::updateFrictionState

  void RigidBodyUnilateralContact::accumulateFrictionCoupling(
      mfem::SparseMatrix& coupling,
      const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    // the interior point resolution carries no J_uc^f coupling: the
    // dependence of the friction loads on the friction forces is the loads
    // block of the extended coupled system, and the bound of the friction
    // force is the cone radius of the barrier equation
    if (this->hasInteriorPointFriction()) {
      return;
    }
    // J_uc^f of the variant 5 linearization of R5.03.52 (eq-337-339): the
    // friction load mu P tau of a slipping node depends on the normal
    // multiplier P, and the coupled Newton iteration on the system with the
    // multipliers as unknowns is consistent only if this dependence is
    // linearized. The entry is mu tau per degree of freedom of the node, in
    // the row of the exposed normal row of the node: the caller multiplies
    // by the row scale. The slip direction is the LIVE direction h/|h| of
    // addFrictionContribution, at the same estimate of the unknowns: the
    // residual, the (1, 1) slip tangent and the (1, 2) coupling are
    // consistent. The stick nodes carry their friction force in the
    // tangential rows, which the enforcement already couples; the open nodes
    // carry no coupling
    if (!this->hasFriction()) {
      return;
    }
    const auto mu = this->friction_coefficient;
    auto tau = mfem::Vector(this->mesh_dimension);
    auto discarded = mfem::Vector(this->mesh_dimension);
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if ((!this->active_rows[r]) || (this->sticking_rows[r] != 0)) {
        continue;
      }
      const auto exposed = this->exposed_normal_rows[r];
      if ((exposed < 0) || (exposed >= row_multipliers.Size()) ||
          (this->computeSlipDirection(r, u, tau, discarded) == real{})) {
        continue;
      }
      const auto& dofs = this->row_dofs[r];
      for (int d = 0; d != this->mesh_dimension; ++d) {
        coupling.Add(exposed, dofs[d], mu * tau[d]);
      }
    }
  }  // end of RigidBodyUnilateralContact::accumulateFrictionCoupling

  void RigidBodyUnilateralContact::notifyEssentialContactDofs(
      const std::vector<size_type>& dofs) noexcept {
    // the exposed rows may change: the rows acting only on the essential
    // degrees of freedom are withheld, see rebuildExposedData. This is called
    // by the enforcement at the beginning of its build, before the validation
    // of the rows
    const auto changed = (dofs != this->contact_essential_dofs);
    this->contact_essential_dofs = dofs;
    // in parallel computations of the mortar discretization, the rebuild of
    // the exposed data is a collective operation, the remote essential degrees
    // of freedom being gathered, see rebuildExposedData: the change must
    // therefore be decided on all the processes, else the processes seeing a
    // change would skip the collective of the others
    auto rebuild = changed;
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      rebuild = isTrueOnAnyProcess(this->comm, rebuild);
    }
#endif /* MFEM_USE_MPI */
    if (rebuild) {
      this->rebuildExposedData();
    }
  }  // end of RigidBodyUnilateralContact::notifyEssentialContactDofs

  bool RigidBodyUnilateralContact::addFrictionContribution(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& normal_multipliers,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian) noexcept {
    try {
      if (!this->hasFriction()) {
        return true;
      }
      // the reduced SOCCP (scope 2): the contact action enters the residual
      // as the resolved loads. The normal reaction pushes the node away from
      // the body (+P n_r, the contact normal pointing from the structure
      // into the body) and the friction force is opposite to the slip. The
      // jacobian only receives the rotation of the normal force on a curved
      // body: the variation of the forces belongs to the displacement
      // correction of the reduced SOCCP, which is the Newton correction of the
      // resolution
      if (this->hasInteriorPointContactResolution()) {
        const auto dim = this->mesh_dimension;
        const auto n_t = dim - 1;
        const auto n_rows = this->candidate_matrix->Height();
        if ((this->ip_contact_normal_forces.Size() != n_rows) ||
            (this->ip_contact_friction_forces.Size() != n_rows * n_t)) {
          // not resolved yet: no contact load
          return true;
        }
        if (this->isMortar()) {
          // the mortar discretization: the contact load is the distributed
          // reaction of the mortar rows mapped back to the structure, which
          // the reduced SOCCP resolves, and not the collocated nodal loads
          // below. The two coincide when the biorthogonality condition
          // collapses the mortar rows to the nodal rows (flat patch), the
          // distributed load being the one the equilibrium of the reduced
          // SOCCP belongs to on a curved patch, see issue #637
          if (this->ip_contact_mortar_load.Size() == 0) {
            // not resolved yet: no contact load
            return true;
          }
          const auto n_load = std::min(this->ip_contact_mortar_load.Size(),
                                       residual.Size());
          for (int i = 0; i != n_load; ++i) {
            residual[i] += this->ip_contact_mortar_load[i];
          }
          return true;
        }
        for (int r = 0; r != n_rows; ++r) {
          const auto P = this->ip_contact_normal_forces[r];
          const auto& n_r = this->row_normals[r];
          const auto& dofs = this->row_dofs[r];
          for (int d = 0; d != dim; ++d) {
            residual[dofs[d]] += P * n_r[d];
          }
          if (P <= 0.0) {
            // the node carries no contact: no friction force
            continue;
          }
          if ((!this->small_strain) && (this->rigid_body.has_value())) {
            this->addNodeCurvature(jacobian, r, P, u);
          }
          mfem::Vector t1(dim), t2(dim);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          for (std::size_t k = 0; k < n_t; ++k) {
            const auto Tk =
                this->ip_contact_friction_forces[static_cast<std::size_t>(r) *
                                                     n_t +
                                                 k];
            if (Tk == 0.0) {
              continue;
            }
            const auto& t = (k == 0) ? t1 : t2;
            for (int d = 0; d != dim; ++d) {
              residual[dofs[d]] -= Tk * t[d];
            }
          }
        }
        return true;
      }
      // the interior point resolution: the friction forces of the extended
      // coupled system enter the residual as -T_spatial, T in the tangent
      // basis. The jacobian receives nothing: the slip rows, the loads and
      // the barrier Hessian belong to the extended system, see
      // assembleCoupledSystemWithFriction
      if (this->hasInteriorPointFriction()) {
        const auto dim = this->mesh_dimension;
        const auto n_t = dim - 1;
        const auto n_rows = this->candidate_matrix->Height();
        for (int r = 0; r != n_rows; ++r) {
          if ((!this->active_rows[r]) ||
              (static_cast<std::size_t>(r) >= this->ipf_cone_radii.Size()) ||
              (this->ipf_cone_radii[r] <= 0.0)) {
            continue;
          }
          mfem::Vector t1(dim), t2(dim);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          const auto& dofs = this->row_dofs[r];
          for (std::size_t k = 0; k < n_t; ++k) {
            const auto Tk =
                this->ipf_friction_forces[static_cast<std::size_t>(r) * n_t +
                                          k];
            if (Tk == 0.0) {
              continue;
            }
            const auto& t = (k == 0) ? t1 : t2;
            for (int d = 0; d != dim; ++d) {
              residual[dofs[d]] -= Tk * t[d];
            }
          }
        }
        return true;
      }
      // the friction state is not initialized: no friction force
      if (this->row_semi_multipliers.size() !=
          this->candidate_matrix->Height()) {
        return true;
      }
      const auto mu = this->friction_coefficient;
      // the normal contact is enforced by the exposed rows of the coupled
      // system (rebuildExposedData): the multiplier conjugate to an exposed
      // row is the normal force supported by the contacted node, in physical
      // units, and it sets the Coulomb bound of the tangential law, see the
      // stabilized Lagrangian of R5.03.52 (the friction bound is the normal
      // reaction). A candidate row which is not exposed is open: no normal
      // force, no friction.
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto exposed = this->exposed_normal_rows[r];
        if (exposed < 0 || exposed >= normal_multipliers.Size()) {
          // open node: no normal traction and no friction
          continue;
        }
        // the load is linear with respect to the normal force, tensile or not:
        // the statuses are frozen during the internal solve, and a node whose
        // normal force is tensile at its end leaves the contact, see
        // releaseTensileRows. Discarding the friction of the tensile nodes here
        // would add a nonlinearity on which the Newton iteration may cycle
        const auto normal_force = normal_multipliers[exposed];
        // a sticking node exposes its tangential rows: the friction force is
        // the tangential constraint force carried by the coupled system, the
        // monolithic stick friction row of R5.03.52, and not an external
        // load. Only slipping nodes contribute a force here: the saturated
        // friction force mu P tau. The production mode of R5.03.52
        // (ALGO_RESO_FROT='NEWTON') evaluates the slip direction LIVE:
        // tau = h/|h|, h = Lambda + rho_t_bar s the augmented semi-multiplier
        // at the current estimate of the unknowns (eq-133/207), and
        // linearizes it (eq-410/411):
        //
        //   J_uu^{f,2} = -mu rho_t_bar lambda_n P^tau P^{B(0,1)} P^tau
        //             = bound rho_t_bar (P^tau - tau (x) tau) / |h|
        //
        // which is positive semi-definite and gives the Newton iteration its
        // quadratic convergence inside the slip branch — it is what keeps
        // the marginal front settled instead of oscillating. The statuses
        // remain frozen during the internal solve (eq-282); the direction is
        // a smooth function of the unknowns except on the measure-zero set
        // h = 0, where the force is skipped for this evaluation
        if (this->sticking_rows[r] != 0) {
          continue;
        }
        const auto& dofs = this->row_dofs[r];
        const auto& n_r = this->row_normals[r];
        auto tau = mfem::Vector(this->mesh_dimension);
        auto discarded = mfem::Vector{};
        const auto h_norm = this->computeSlipDirection(r, u, tau, discarded);
        if (h_norm == real{}) {
          // degenerate augmented semi-multiplier: no direction, no force
          continue;
        }
        const auto bound = mu * normal_force;
        for (int d = 0; d != this->mesh_dimension; ++d) {
          residual[dofs[d]] += bound * tau[d];
        }
        // the slip tangent: P^tau P^{B(0,1)} P^tau = (P^tau - tau (x)
        // tau)/|h|, with P^tau = I - n_r (x) n_r; the rotation of the
        // tangent plane with the displacement is neglected, as in R5.03.52
        // (eq-319). The tangent of a tensile node, which is about to leave the
        // contact, is not positive and is discarded
        if (bound <= real{}) {
          continue;
        }
        const auto rho = this->augmentation_factor * this->row_augmentations[r];
        const auto tangent = [&n_r, &tau](const int i, const int j) {
          return (i == j ? real{1.0} : real{}) - n_r[i] * n_r[j] -
                 tau[i] * tau[j];
        };
        for (int d1 = 0; d1 != this->mesh_dimension; ++d1) {
          // the force does not depend on the part of the slip which is
          // discarded, see computeSlipDirection
          auto te = real{};
          for (int d2 = 0; d2 != this->mesh_dimension; ++d2) {
            te += tangent(d1, d2) * discarded[d2];
          }
          for (int d2 = 0; d2 != this->mesh_dimension; ++d2) {
            const auto t = (tangent(d1, d2) - te * discarded[d2]) / h_norm;
            if (t != real{}) {
              jacobian.Add(dofs[d1], dofs[d2], bound * rho * t);
            }
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::addFrictionContribution

  bool RigidBodyUnilateralContact::hasInteriorPointFriction() const noexcept {
    return this->friction_method == "InteriorPoint";
  }

  bool RigidBodyUnilateralContact::hasInteriorPointContactResolution()
      const noexcept {
    return this->friction_method == "InteriorPointContact";
  }

  bool RigidBodyUnilateralContact::resolveInteriorPointContact(
      Context& ctx,
      const mfem::Vector& u,
      mfem::Solver& ls,
      const mfem::Operator& A,
      const mfem::Vector& res_primary,
      const std::vector<int>& primary_dofs,
      const real tol,
      InteriorPointContactResolution::Result& result) noexcept {
    try {
      // the mortar discretization resolves the reduced SOCCP on the mortar
      // rows, see resolveInteriorPointContactMortar and issue #637
      if (this->isMortar()) {
        return this->resolveInteriorPointContactMortar(
            ctx, u, ls, A, res_primary, primary_dofs, tol, result);
      }
      const auto dim = this->mesh_dimension;
      const auto n_rows = this->candidate_matrix->Height();
      // the primary index of each dof, indexed by the full dof number: -1
      // when its displacement is imposed. In parallel computations, the
      // essential dofs are primary dofs
      std::vector<int> primary_of(this->candidate_matrix->Width(), -1);
      for (std::size_t p = 0; p != primary_dofs.size(); ++p) {
        primary_of[primary_dofs[p]] = static_cast<int>(p);
      }
      for (const auto dof : this->contact_essential_dofs) {
        if (static_cast<std::size_t>(dof) < primary_of.size()) {
          primary_of[dof] = -1;
        }
      }
      std::vector<mfem::Vector> normals;
      std::vector<std::vector<int>> node_dofs;
      std::vector<real> gaps;
      std::vector<mfem::Vector> slips;
      // the candidate row of each SOCCP node: the resolved forces are
      // compacted (some rows are withheld), and they are scattered back to
      // the candidate layout for the residual contribution
      std::vector<int> row_of;
      // the candidate rows whose normal displacement is imposed
      std::vector<int> imposed_rows;
      mfem::Vector row_u(n_rows);
      this->candidate_matrix->Mult(u, row_u);
      normals.reserve(n_rows);
      node_dofs.reserve(n_rows);
      gaps.reserve(n_rows);
      slips.reserve(n_rows);
      for (int r = 0; r != n_rows; ++r) {
        std::vector<int> dofs(dim);
        auto is_free = false;
        for (int d = 0; d != dim; ++d) {
          dofs[d] = primary_of[this->row_dofs[r][d]];
          is_free = is_free ||
                    ((dofs[d] != -1) && (std::abs(this->row_normals[r][d]) >
                                         discarded_component_tolerance));
        }
        if (!is_free) {
          // the normal displacement is imposed: the normal force is the
          // boundary reaction
          imposed_rows.push_back(r);
          continue;
        }
        // the physical gap at the current estimate: the stored row gaps
        // read `row . u - h sigma d` (the refreshed ones) or `-h sigma d`
        // (the frozen ones, small strain hypothesis): subtracting the row
        // action at the current estimate recovers the distance in both
        // cases. The row action is recomputed here: under the small strain
        // hypothesis the stored work vector is not refreshed
        const auto gap = RigidBodyUnilateralContact::physicalGap(
            row_u[r], this->row_gaps[r], this->row_scales[r]);
        // the clearance cutoff: a candidate node farther than the cutoff
        // from the rigid body outer surface is not a contact candidate of
        // the second-order cone complementarity problem (the paper models
        // declared near-contact points). The clearances are evaluated again
        // at each Newton iteration, and
        // `areInteriorPointContactLawsSatisfied` checks that the withheld
        // nodes do not penetrate the body
        if (gap > this->clearance_cutoff) {
          continue;
        }
        row_of.push_back(r);
        normals.push_back(this->row_normals[r]);
        node_dofs.push_back(std::move(dofs));
        gaps.push_back(gap);
        slips.push_back(this->computeSlip(r, u));
      }
#ifdef MFEM_USE_MPI
      const auto* A_par = dynamic_cast<const mfem::HypreParMatrix*>(&A);
#endif
      const auto* A_sp = dynamic_cast<const mfem::SparseMatrix*>(&A);
      if ((A_sp == nullptr)
#ifdef MFEM_USE_MPI
          && (A_par == nullptr)
#endif
      ) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContact: the "
            "jacobian must be a sparse or a hypre parallel matrix");
      }
#ifdef MFEM_USE_MPI
      if (A_par != nullptr) {
        // the parallel computations: the coupled system is assembled in
        // the interleaved ordering (see InteriorPointContactParallelModel).
        // Every rank participates, whether or not it owns contact rows: the
        // collectives of the driver must stay uniform across the
        // processes. The builder and the driver accept an empty contact row
        // set: an early return here would deadlock the other ranks
        const auto n_loc = static_cast<int>(normals.size());
        mfem::SparseMatrix B_t(n_loc * dim, A_par->NumCols());
        mfem::Vector w_t(n_loc * dim);
        const auto valid_rows = buildInteriorPointContactRows(
            ctx, dim, this->friction_coefficient, normals, node_dofs, B_t, gaps,
            slips, w_t);
        if (!isTrueOnAllProcesses(A_par->GetComm(), valid_rows)) {
          return ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::resolveInteriorPointContact: "
              "invalid contact rows");
        }
        B_t.Finalize();
        // the dimensionless problem, as in the sequential computations
        mfem::Vector diagonal;
        A_par->GetDiag(diagonal);
        const auto scaling = InteriorPointContactScaling(
            diagonal, B_t, res_primary, w_t, static_cast<int>(dim),
            [comm = A_par->GetComm()](const real v) {
              auto maximum = v;
              MPI_Allreduce(MPI_IN_PLACE, &maximum, 1,
                            mfem_mgis::mpi_type<real>, MPI_MAX, comm);
              return maximum;
            });
        mfem::SparseMatrix factors(scaling.getFactors());
        const mfem::HypreParMatrix parallel_factors(
            A_par->GetComm(), A_par->GetGlobalNumCols(),
            const_cast<HYPRE_BigInt*>(A_par->GetColStarts()), &factors);
        const auto scaled_A = std::unique_ptr<mfem::HypreParMatrix>(
            mfem::RAP(A_par, &parallel_factors));
        *scaled_A *= 1 / scaling.getStiffness();
        auto scaled_res = res_primary;
        scaling.scale(scaled_res, w_t);
        auto params = InteriorPointContact::Parameters{};
        params.complementarity = scaling.getComplementarity();
        // the resolution of the condensed problem is the default one
        if (!InteriorPointContactResolution::solveCondensedProblem(
                ctx, *scaled_A, B_t, scaled_res, w_t, static_cast<int>(dim),
                tol, params, false, 300, result.driver)) {
#ifdef MFEM_USE_MUMPS
          // the coupled system is factorized by MUMPS (the parallel direct
          // solver): the iterative solver of the problem is not robust on
          // the ill-conditioned saddle systems of the interior point
          // iterations, and the sequential route factorizes its system with
          // a direct solver as well (UMFPack)
          mfem::MUMPSSolver coupled_ls(A_par->GetComm());
          const InteriorPointContactParallelModel model(
              ctx, A_par->GetComm(), *scaled_A, B_t, scaled_res, w_t,
              primary_dofs, n_loc, dim, coupled_ls);
#else
          const InteriorPointContactParallelModel model(
              ctx, A_par->GetComm(), *scaled_A, B_t, scaled_res, w_t,
              primary_dofs, n_loc, dim, ls);
#endif
          result.driver =
              InteriorPointContactResolution::solveFromSeveralStartingPoints(
                  ctx, model, n_loc, static_cast<int>(dim), tol, params);
        }
        if (!result.driver.converged) {
          return ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::resolveInteriorPointContact: " +
              (result.driver.failure.empty() ? "the driver did not converge"
                                             : result.driver.failure));
        }
        scaling.unscale(result.driver);
        InteriorPointContactResolution::mapBack(
            result, B_t, static_cast<int>(dim), this->friction_coefficient);
        result.stiffness = scaling.getStiffness();
      }
#endif
      if (A_sp != nullptr) {
        result = InteriorPointContactResolution::solve(
            ctx, ls, *A_sp, res_primary, dim, this->friction_coefficient,
            normals, node_dofs, gaps, slips, tol);
        if (!result.failure.empty()) {
          return ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::resolveInteriorPointContact: " +
              result.failure);
        }
      }
      // the forces, and the gaps and slips in balance with them, are scattered
      // back to the candidate layout. The withheld rows carry no contact load
      const auto n_t = dim - 1;
      this->ip_contact_stiffness = result.stiffness;
      this->ip_contact_normal_forces.SetSize(n_rows);
      this->ip_contact_friction_forces.SetSize(n_rows * n_t);
      this->ip_contact_gaps.SetSize(n_rows);
      this->ip_contact_slips.resize(n_rows);
      this->ip_contact_normal_forces = 0.0;
      this->ip_contact_friction_forces = 0.0;
      this->ip_contact_gaps = 0.0;
      for (const auto r : imposed_rows) {
        this->ip_contact_gaps[r] = RigidBodyUnilateralContact::physicalGap(
            row_u[r], this->row_gaps[r], this->row_scales[r]);
      }
      // largest normal force and largest product of a contact force and of the
      // associated gap and slip, which is null if the contact laws are
      // satisfied
      auto maxima = std::array<real, 2>{};
      for (std::size_t i = 0; i != row_of.size(); ++i) {
        const auto rt = mfem::Vector(result.driver.rt.GetData() + i * dim, dim);
        const auto wt = mfem::Vector(result.driver.wt.GetData() + i * dim, dim);
        maxima[0] = std::max(maxima[0], static_cast<real>(result.P[i]));
        maxima[1] = std::max(maxima[1], static_cast<real>(rt * wt));
      }
#ifdef MFEM_USE_MPI
      if (A_par != nullptr) {
        MPI_Allreduce(MPI_IN_PLACE, maxima.data(), 2, mfem_mgis::mpi_type<real>,
                      MPI_MAX, A_par->GetComm());
      }
#endif /* MFEM_USE_MPI */
      this->ip_contact_largest_force = maxima[0];
      this->ip_contact_complementarity = maxima[1];
      for (std::size_t i = 0; i != row_of.size(); ++i) {
        const auto r = row_of[i];
        for (int d = 0; d != dim; ++d) {
          if (node_dofs[i][d] != -1) {
            gaps[i] -= normals[i][d] * result.du[node_dofs[i][d]];
            slips[i][d] += result.du[node_dofs[i][d]];
          }
        }
        this->ip_contact_normal_forces[r] = result.P[i];
        this->ip_contact_gaps[r] = gaps[i];
        this->ip_contact_slips[r] = slips[i];
        mfem::Vector t1(dim), t2(dim);
        computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
        for (int k = 0; k != n_t; ++k) {
          // the friction force is undetermined in a direction whose
          // displacement is imposed: it belongs to the boundary reaction
          const auto& t = (k == 0) ? t1 : t2;
          auto is_free = false;
          for (int d = 0; d != dim; ++d) {
            is_free =
                is_free || ((node_dofs[i][d] != -1) &&
                            (std::abs(t[d]) > discarded_component_tolerance));
          }
          if (is_free) {
            this->ip_contact_friction_forces[r * n_t + k] =
                result.T[i * n_t + k];
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::resolveInteriorPointContact

  bool RigidBodyUnilateralContact::resolveInteriorPointContactMortar(
      Context& ctx,
      const mfem::Vector& u,
      mfem::Solver& ls,
      const mfem::Operator& A,
      const mfem::Vector& res_primary,
      const std::vector<int>& primary_dofs,
      const real tol,
      InteriorPointContactResolution::Result& result) noexcept {
    try {
      const auto dim = this->mesh_dimension;
      const auto n_rows = this->candidate_matrix->Height();
      // the reduced SOCCP of the mortar discretization is restricted to
      // sequential computations: the mortar rows act on the degrees of
      // freedom owned by the other processes in parallel computations, which
      // the per-process SOCCP does not carry, see issue #637
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContactMortar: "
            "the mortar discretization does not support the interior point "
            "contact resolution in parallel computations: the mortar rows "
            "act on degrees of freedom owned by the other processes, see "
            "issue #637");
      }
#endif /* MFEM_USE_MPI */
      const auto* const A_sp = dynamic_cast<const mfem::SparseMatrix*>(&A);
      if (A_sp == nullptr) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContactMortar: "
            "the jacobian must be a sparse matrix");
      }
      // the primary index of each true degree of freedom: -1 when its
      // displacement is imposed or when it is not a degree of freedom of this
      // problem
      std::vector<int> primary_of(this->candidate_matrix->Width(), -1);
      for (std::size_t p = 0; p != primary_dofs.size(); ++p) {
        primary_of[primary_dofs[p]] = static_cast<int>(p);
      }
      for (const auto dof : this->contact_essential_dofs) {
        if (static_cast<std::size_t>(dof) < primary_of.size()) {
          primary_of[dof] = -1;
        }
      }
      // the integrated tangential rows of all the candidate rows: the active
      // set and the stick states are inert under the reduced SOCCP
      std::vector<std::vector<MortarTangentRow>> tangent_rows;
      if (!this->computeMortarTangentRows(tangent_rows, true)) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContactMortar: "
            "the integrated tangential rows could not be computed");
      }
      // the action of the normal rows at the current estimate and the
      // weighted gap: the stored row gaps read row . u + G(u), G being the
      // weighted gap, so G = row_gaps - row . u
      mfem::Vector row_u(n_rows);
      this->candidate_matrix->Mult(u, row_u);
      // the candidate rows retained by the reduced SOCCP: the rows whose
      // normal displacement is not wholly imposed and whose effective gap is
      // within the clearance cutoff
      std::vector<int> row_of;
      std::vector<int> imposed_rows;
      for (int r = 0; r != n_rows; ++r) {
        // the normal row acts on a free degree of freedom with a significant
        // entry: the normal force is not wholly the boundary reaction
        auto is_free = false;
        for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
          const auto col = this->candidate_matrix->GetRowColumns(r)[j];
          const auto v = this->candidate_matrix->GetRowEntries(r)[j];
          if ((primary_of[col] != -1) &&
              (std::abs(v) > discarded_component_tolerance)) {
            is_free = true;
            break;
          }
        }
        if (!is_free) {
          imposed_rows.push_back(r);
          continue;
        }
        // the effective gap: the weighted gap divided by the nodal weight, a
        // length as in the node-to-segment method, to which the clearance
        // cutoff applies
        const auto effective_gap =
            (this->row_gaps[r] - row_u[r]) / this->row_scales[r];
        if (effective_gap > this->clearance_cutoff) {
          continue;
        }
        row_of.push_back(r);
      }
      // the rescaled contact rows and the gap-driven kinematic term: one
      // normal row and dim - 1 tangential rows per retained candidate row
      const auto n = static_cast<int>(row_of.size());
      const auto nd = n * dim;
      const auto N = A_sp->Height();
      mfem::SparseMatrix B_t(nd, N);
      mfem::Vector w_t(nd);
      w_t = 0.0;
      const auto mu = this->friction_coefficient;
      for (int i = 0; i != n; ++i) {
        const auto r = row_of[static_cast<std::size_t>(i)];
        // the normal row: the opposite of the mortar normal row, which points
        // from the structure into the rigid body: the contact action of the
        // body on the structure pushes the node away from the body. The
        // columns acting on the imposed degrees of freedom are dropped: their
        // displacement is imposed
        for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
          const auto col = this->candidate_matrix->GetRowColumns(r)[j];
          const auto pidx = primary_of[col];
          if (pidx != -1) {
            B_t.Add(i * dim + 0, pidx,
                    -this->candidate_matrix->GetRowEntries(r)[j]);
          }
        }
        // the weighted gap at the current estimate: the normal block of the
        // kinematic equation
        w_t[i * dim + 0] = this->row_gaps[r] - row_u[r];
        // the tangential rows: the slip weighted against the dual shape
        // functions, scaled by the friction coefficient as in the
        // node-to-segment rows. The rows are folded in sequential
        // computations: the weighted slip reads the action of the folded row
        // minus the folded right-hand side
        for (int k = 0; k != dim - 1; ++k) {
          const auto& tangent_row =
              tangent_rows[static_cast<std::size_t>(r)]
                          [static_cast<std::size_t>(k)];
          auto weighted_slip = -tangent_row.rhs;
          for (const auto& [col, v] : tangent_row.entries) {
            const auto pidx = primary_of[col];
            if (pidx != -1) {
              B_t.Add(i * dim + 1 + k, pidx, mu * v);
              weighted_slip += v * u[col];
            }
          }
          w_t[i * dim + 1 + k] = mu * weighted_slip;
        }
      }
      // the resolution: the dimensionless problem, the Mehrotra path following
      // and the mapping back are shared with the node-to-segment discretization
      result = InteriorPointContactResolution::solveFromRows(
          ctx, ls, *A_sp, res_primary, B_t, w_t, dim, mu, tol);
      if (!result.failure.empty()) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContactMortar: " +
            result.failure);
      }
      // the forces are scattered back to the candidate layout. The reaction
      // normal component is conjugate to the weighted gap: the nodal normal
      // force is lambda_i w_i, the reaction times the nodal weight of the dual
      // basis. The friction force is the reaction tangential component, scaled
      // by mu and by the nodal weight
      const auto n_t = dim - 1;
      this->ip_contact_stiffness = result.stiffness;
      this->ip_contact_normal_forces.SetSize(n_rows);
      this->ip_contact_friction_forces.SetSize(n_rows * n_t);
      this->ip_contact_gaps.SetSize(n_rows);
      this->ip_contact_slips.resize(n_rows);
      this->ip_contact_normal_forces = 0.0;
      this->ip_contact_friction_forces = 0.0;
      this->ip_contact_gaps = 0.0;
      // the displacement correction of the reduced SOCCP scattered to the true
      // degrees of freedom: the gaps and the slips predicted by the linearized
      // problem are stored at the corrected position, as in the node-to-segment
      // discretization, so that areInteriorPointContactLawsSatisfied compares
      // them to the collocated gaps and slips of the corrected estimate without
      // a lag between the linearized problem and the law check
      mfem::Vector du_true(this->candidate_matrix->Width());
      du_true = 0.0;
      for (int dof = 0; dof != this->candidate_matrix->Width(); ++dof) {
        const auto p = primary_of[dof];
        if ((p != -1) && (static_cast<std::size_t>(p) < result.du.Size())) {
          du_true[dof] = result.du[p];
        }
      }
      // the action of the normal rows on the correction: the effective gap at
      // the corrected position reads the stored row gaps minus the row action
      // at the current estimate minus the action of the correction
      mfem::Vector row_du(n_rows);
      this->candidate_matrix->Mult(du_true, row_du);
      for (const auto r : imposed_rows) {
        this->ip_contact_gaps[r] =
            (this->row_gaps[r] - row_u[r] - row_du[r]) / this->row_scales[r];
      }
      auto maxima = std::array<real, 2>{};
      for (int i = 0; i != n; ++i) {
        const auto r = row_of[static_cast<std::size_t>(i)];
        const auto rt = mfem::Vector(result.driver.rt.GetData() + i * dim, dim);
        const auto wt = mfem::Vector(result.driver.wt.GetData() + i * dim, dim);
        maxima[0] = std::max(maxima[0], static_cast<real>(result.P[i]));
        maxima[1] = std::max(maxima[1], static_cast<real>(rt * wt));
        // the nodal normal force: the reaction conjugate to the weighted gap
        // times the nodal weight
        this->ip_contact_normal_forces[r] =
            result.P[i] * this->row_scales[r];
        this->ip_contact_gaps[r] =
            (this->row_gaps[r] - row_u[r] - row_du[r]) / this->row_scales[r];
        // the friction force is the reaction tangential component, scaled by
        // mu and by the nodal weight
        for (int k = 0; k != n_t; ++k) {
          this->ip_contact_friction_forces[static_cast<std::size_t>(r) * n_t +
                                           static_cast<std::size_t>(k)] =
              result.T[static_cast<std::size_t>(i) * n_t +
                       static_cast<std::size_t>(k)] *
              this->row_scales[r];
        }
        // the slip predicted by the linearized problem at the node, at the
        // corrected position: the collocated slip of the node plus the
        // correction of its degrees of freedom. The mortar weighted slip is
        // integrated over the contact elements, while the law check measures
        // the collocated slip computeSlip and removes its normal component:
        // the collocated slip is the one the two can be consistent with, see
        // issue #637
        auto slip = this->computeSlip(r, u);
        for (int d = 0; d != dim; ++d) {
          const auto dof = this->row_dofs[r][d];
          if ((dof >= 0) &&
              (static_cast<std::size_t>(dof) < du_true.Size())) {
            slip[d] += du_true[dof];
          }
        }
        this->ip_contact_slips[r] = slip;
      }
      this->ip_contact_largest_force = maxima[0];
      this->ip_contact_complementarity = maxima[1];
      // the distributed contact load: the reaction of the mortar rows mapped
      // back to the structure, B_t^T r, which is the load the equilibrium of
      // the reduced SOCCP belongs to. It is scattered to the true degrees of
      // freedom of the problem and enters the residual in place of the
      // collocated nodal loads of the node-to-segment discretization, which
      // it generalizes: the biorthogonality condition collapses the mortar
      // rows to the nodal rows on a flat patch, where the two coincide, see
      // addFrictionContribution and issue #637
      this->ip_contact_mortar_load.SetSize(this->true_vsize);
      this->ip_contact_mortar_load = 0.0;
      if (result.load.Size() == primary_dofs.size()) {
        for (std::size_t p = 0; p != primary_dofs.size(); ++p) {
          const auto dof = primary_dofs[p];
          if ((dof >= 0) && (static_cast<std::size_t>(dof) < this->true_vsize)) {
            this->ip_contact_mortar_load[dof] = -result.load[p];
          }
        }
      } else {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::resolveInteriorPointContactMortar: "
            "the resolved load and the primary degrees of freedom are "
            "inconsistent");
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::resolveInteriorPointContactMortar

  bool RigidBodyUnilateralContact::areInteriorPointContactLawsSatisfied(
      const mfem::Vector& u, const real largest_displacement) const noexcept {
    const auto n_rows = this->candidate_matrix->Height();
    if ((this->ip_contact_normal_forces.Size() != n_rows) ||
        (this->ip_contact_gaps.Size() != n_rows) ||
        (this->ip_contact_slips.size() != static_cast<std::size_t>(n_rows))) {
      return false;
    }
    // the precision is relative to the deformations created by the contact
    // forces, which may be much smaller than the displacements, e.g. if the
    // body slides over a long distance. It can't be better than the round-off
    // errors on the displacements and on the positions of the nodes
    const auto deformation =
        this->ip_contact_stiffness > 0
            ? this->ip_contact_largest_force / this->ip_contact_stiffness
            : real{};
    auto tolerance =
        std::max(real{1e-8} * deformation, real{1e-12} * largest_displacement);
    if (std::isfinite(this->clearance_cutoff)) {
      tolerance = std::max(tolerance, real{1e-14} * this->clearance_cutoff);
    }
    // the tolerance of the resolution is relative to the forces which were not
    // balanced before it: the contact laws are not satisfied precisely enough
    // if these forces were much larger than the contact forces
    if ((deformation > tolerance) &&
        (this->ip_contact_complementarity >
         this->ip_contact_largest_force * tolerance)) {
      return false;
    }
    mfem::Vector row_u(n_rows);
    this->candidate_matrix->Mult(u, row_u);
    for (int r = 0; r != n_rows; ++r) {
      const auto gap = RigidBodyUnilateralContact::physicalGap(
          row_u[r], this->row_gaps[r], this->row_scales[r]);
      // whatever its force, and even if it has been discarded from the
      // linearized problem, a node does not penetrate the rigid body
      if (gap < std::min(this->ip_contact_gaps[r], real{}) - tolerance) {
        return false;
      }
      if (this->ip_contact_normal_forces[r] <=
          this->ip_contact_stiffness * tolerance) {
        continue;
      }
      // the gap and the slip of a node which supports a force are the ones of
      // the linearized problem, in which the contact laws are satisfied
      if (std::abs(gap - this->ip_contact_gaps[r]) > tolerance) {
        return false;
      }
      // the displacement of the rigid body in contact with the node depends on
      // the position of the node: the slip is not a linear function either
      auto slip_error = this->computeSlip(r, u);
      slip_error -= this->ip_contact_slips[r];
      slip_error.Add(-(slip_error * this->row_normals[r]),
                     this->row_normals[r]);
      if (slip_error.Normlinf() > tolerance) {
        return false;
      }
    }
    return true;
  }  // end of RigidBodyUnilateralContact::areInteriorPointContactLawsSatisfied

  bool RigidBodyUnilateralContact::getInteriorPointContactForces(
      mfem::Vector& P, mfem::Vector& T) const noexcept {
    if ((this->ip_contact_normal_forces.Size() == 0) ||
        (this->ip_contact_friction_forces.Size() == 0)) {
      return false;
    }
    P = this->ip_contact_normal_forces;
    T = this->ip_contact_friction_forces;
    return true;
  }  // end of RigidBodyUnilateralContact::getInteriorPointContactForces

  bool RigidBodyUnilateralContact::actOnContactCandidates(
      const mfem::SparseMatrix& rows) const noexcept {
    for (int i = 0; i != rows.Height(); ++i) {
      for (int k = 0; k != rows.RowSize(i); ++k) {
        if (rows.GetRowEntries(i)[k] == real{}) {
          continue;
        }
        const auto column = rows.GetRowColumns(i)[k];
        if (std::any_of(this->row_dofs.begin(), this->row_dofs.end(),
                        [column](const auto& dofs) {
                          return std::find(std::begin(dofs), std::end(dofs),
                                           column) != std::end(dofs);
                        })) {
          return true;
        }
      }
    }
    return false;
  }  // end of RigidBodyUnilateralContact::actOnContactCandidates

  bool RigidBodyUnilateralContact::collectInteriorPointFrictionState(
      std::vector<int>& active_rows, std::size_t& n_t) const noexcept {
    if (!this->hasInteriorPointFriction()) {
      return false;
    }
    const auto n_rows = this->candidate_matrix->Height();
    n_t = this->mesh_dimension - 1;
    active_rows.clear();
    // the friction unknowns are the active candidate rows carrying a
    // positive cone radius, in the candidate order: the rows without radius
    // carry no friction (T = 0), their barrier equation and their load
    // vanish, and they are left out of the extended system
    for (int r = 0; r != n_rows; ++r) {
      if ((this->active_rows[r]) &&
          (static_cast<std::size_t>(r) < this->ipf_cone_radii.Size()) &&
          (this->ipf_cone_radii[r] > 0.0)) {
        active_rows.push_back(r);
      }
    }
    return true;
  }

  bool RigidBodyUnilateralContact::buildInteriorPointFrictionSystem(
      Context& ctx,
      const mfem::Vector& u,
      mfem::SparseMatrix& rows,
      mfem::SparseMatrix& loads,
      mfem::SparseMatrix& hessian,
      mfem::Vector& rhs) const noexcept {
    // the body allocates (the slip vector, the gathered Hessian): a throwing
    // call is registered, never propagated out of this noexcept function,
    // see the A34 pattern
    try {
      std::vector<int> active;
      std::size_t n_t = 0;
      if (!this->collectInteriorPointFrictionState(active, n_t)) {
        return false;
      }
      // the caller sizes the blocks from the enforcement record captured at
      // the last build: a stale record would make an `Add` beyond the height an
      // assert abort out of this noexcept function, so the blocks are checked
      // against the current active set and the failure is registered
      if ((rows.Height() < static_cast<int>(active.size()) * n_t) ||
          (loads.Width() < static_cast<int>(active.size()) * n_t) ||
          (hessian.Height() < static_cast<int>(active.size()) * n_t) ||
          (rhs.Size() < active.size() * n_t)) {
        return ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::buildInteriorPointFrictionSystem: the "
            "interior point friction blocks are smaller than the current "
            "active "
            "set, the enforcement record is stale");
      }
      const auto n_rows = this->candidate_matrix->Height();
      const auto dim = this->mesh_dimension;
      // the slips at the current estimate, in the tangent basis: the barrier
      // equations rhs = sigma(u) + mu_b g(T) are filled by the component, the
      // blocks of the nodes which carry no friction vanishing
      mfem::Vector sigma(n_rows * n_t);
      sigma = 0.0;
      for (int r = 0; r != n_rows; ++r) {
        const auto s = this->computeSlip(r, u);
        mfem::Vector t1(dim), t2(dim);
        computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
        for (std::size_t k = 0; k < n_t; ++k) {
          const auto& t = (k == 0) ? t1 : t2;
          real st = 0.0;
          for (int d = 0; d != dim; ++d) {
            st += s[d] * t[d];
          }
          sigma[static_cast<std::size_t>(r) * n_t + k] = st;
        }
      }
      if (!this->ipf.barrierResidual(ctx, this->ipf_friction_forces, sigma,
                                     rhs)) {
        return false;
      }
      // the slip rows d sigma / d u and the loads d(residual) / d T: the
      // friction force of a node acts on its dofs through the tangent basis,
      // the load entering the residual as -T_spatial, see
      // addFrictionContribution
      auto essential_dofs = this->contact_essential_dofs;
      std::sort(essential_dofs.begin(), essential_dofs.end());
      for (std::size_t j = 0; j < active.size(); ++j) {
        const auto r = active[j];
        mfem::Vector t1(dim), t2(dim);
        computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
        for (std::size_t k = 0; k < n_t; ++k) {
          const auto& t = (k == 0) ? t1 : t2;
          const auto unknown = j * n_t + k;
          auto is_slip_imposed = true;
          for (int d = 0; d != dim; ++d) {
            const auto dof = this->row_dofs[r][d];
            const auto is_essential = std::binary_search(
                essential_dofs.begin(), essential_dofs.end(), dof);
            rows.Add(static_cast<int>(unknown), dof, t[d]);
            // the friction force is balanced by the reaction of an essential
            // degree of freedom, whose equation, kept in the parallel coupled
            // system, is a null correction
            if (!is_essential) {
              loads.Add(dof, static_cast<int>(unknown), -t[d]);
            }
            is_slip_imposed = is_slip_imposed &&
                              (is_essential || (std::abs(t[d]) <=
                                                discarded_component_tolerance));
          }
          // the equation of a node which sticks is a null slip. If the slip is
          // imposed by the Dirichlet boundary conditions, this equation has no
          // unknown: the friction force of the node is not modified
          if (is_slip_imposed && (!std::isfinite(this->ipf_cone_radii[r]))) {
            hessian.Add(static_cast<int>(unknown), static_cast<int>(unknown),
                        1);
            rhs[static_cast<std::size_t>(r) * n_t + k] = 0;
          }
        }
      }
      // the barrier Hessian: the component assembles the block diagonal per
      // candidate row, the blocks of the active rows are gathered in the
      // extension order. The entries are read row major: the zero entries of
      // the block diagonal are not stored, and the element access of a
      // finalized sparse matrix aborts on them
      const auto full = static_cast<int>(n_rows * n_t);
      mfem::SparseMatrix full_hessian(full, full);
      if (!this->ipf.primalDualHessian(ctx, this->ipf_friction_forces,
                                       full_hessian)) {
        return false;
      }
      full_hessian.Finalize();
      const auto* h_rows = full_hessian.GetI();
      const auto* h_cols = full_hessian.GetJ();
      const auto* h_vals = full_hessian.GetData();
      for (std::size_t j = 0; j < active.size(); ++j) {
        const auto r = active[j];
        for (int k1 = 0; k1 < n_t; ++k1) {
          const auto hrow = static_cast<int>(r * n_t) + k1;
          for (int e = h_rows[hrow]; e < h_rows[hrow + 1]; ++e) {
            const auto k2 = h_cols[e] - static_cast<int>(r * n_t);
            if ((k2 >= 0) && (static_cast<std::size_t>(k2) < n_t)) {
              hessian.Add(static_cast<int>(j * n_t) + k1,
                          static_cast<int>(j * n_t) + k2, h_vals[e]);
            }
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }

  void RigidBodyUnilateralContact::addInteriorPointFrictionCorrections(
      const std::vector<int>& active_rows,
      const std::size_t n_t,
      const real* corrections) const noexcept {
    // the friction forces are corrected with the fraction-to-the-boundary
    // rule of the balls: the coupled Newton iteration carries no step length
    // control, and a full Newton step taken at the beginning of the schedule
    // (the barrier anchored far from the path, the friction forces at the
    // center of their balls) can overshoot the boundary of the balls, where
    // the barrier law is singular. The primary and multiplier corrections
    // are applied in full; only the friction block is limited, as in the
    // fraction-to-the-boundary rule of the interior point method: the
    // correction is assembled in the candidate layout and applied to the state
    // by the component, with one step length per node
    const auto size =
        static_cast<std::size_t>(this->ipf_friction_forces.Size());
    if ((size == 0) || (active_rows.empty()) || (n_t == 0)) {
      return;
    }
    mfem::Vector dT(size);
    dT = 0.0;
    for (std::size_t j = 0; j < active_rows.size(); ++j) {
      const auto r = static_cast<std::size_t>(active_rows[j]);
      for (std::size_t k = 0; k < n_t; ++k) {
        dT[r * n_t + k] = corrections[j * n_t + k];
      }
    }
    this->ipf.applyPrimalDualCorrection(this->ipf_friction_forces, dT);
  }

  InteriorPointFriction* RigidBodyUnilateralContact::interiorPointFriction()
      const noexcept {
    return this->hasInteriorPointFriction() ? &this->ipf : nullptr;
  }

  bool RigidBodyUnilateralContact::buildInteriorPointContactRows(
      Context& ctx,
      const int d,
      const real mu,
      const std::vector<mfem::Vector>& normals,
      const std::vector<std::vector<int>>& node_dofs,
      mfem::SparseMatrix& B_t,
      const std::vector<real>& gaps,
      const std::vector<mfem::Vector>& slips,
      mfem::Vector& w_t) {
    const auto n = static_cast<int>(normals.size());
    // a zero node count is valid: a parallel process owning no local contact
    // row builds empty rows and runs the resolution with empty cone blocks
    // (the sequential routes handle the no-contact case before calling this
    // function)
    if ((n < 0) || (static_cast<int>(node_dofs.size()) != n) ||
        (static_cast<int>(gaps.size()) != n) ||
        (static_cast<int>(slips.size()) != n) || (B_t.Height() != n * d) ||
        (w_t.Size() != n * d)) {
      std::ignore = ctx.registerErrorMessage(
          "RigidBodyUnilateralContact::buildInteriorPointContactRows: the "
          "sizes of normals, node_dofs, gaps, slips, B_t and w_t are "
          "inconsistent");
      return false;
    }
    const auto N = B_t.Width();
    for (int i = 0; i < n; ++i) {
      if ((static_cast<int>(normals[i].Size()) != d) ||
          (static_cast<int>(slips[i].Size()) != d) ||
          (static_cast<int>(node_dofs[i].size()) != d)) {
        std::ignore = ctx.registerErrorMessage(
            "RigidBodyUnilateralContact::buildInteriorPointContactRows: the "
            "normal, the slip and the dofs of a node must have a size of d");
        return false;
      }
      // the tangent basis of the contact plane
      mfem::Vector t1(d), t2(d);
      computeTangentBasis(normals[i], d, t1, t2);
      // the normal row: the unit contact normal reversed, pointing from the
      // rigid body into the structure. In the paper's kinematic equation
      // (`M v + f = H^T r`, `r` in the Coulomb cone, its normal component
      // the compression), the contact action of the body on the structure is
      // `H^T r`: the normal row must push the node away from the body, hence
      // the opposite of the contact normal of the constraint (pointing from
      // the structure into the body, `row_normals`)
      for (int k = 0; k != d; ++k) {
        const int dof = node_dofs[i][k];
        if (dof == -1) {
          // the displacement of this dof is imposed
          continue;
        }
        if ((dof < 0) || (dof >= N)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::buildInteriorPointContactRows: a "
              "node dof is out of the structural range");
          return false;
        }
        B_t.Add(i * d + 0, dof, -normals[i][k]);
      }
      // the tangential rows: the tangent basis, scaled by the friction
      // coefficient
      for (int j = 0; j != d - 1; ++j) {
        const auto& t = (j == 0) ? t1 : t2;
        for (int k = 0; k != d; ++k) {
          const int dof = node_dofs[i][k];
          if (dof >= 0) {
            B_t.Add(i * d + 1 + j, dof, mu * t[k]);
          }
        }
      }
      // the gap-driven kinematic term `w_t`, the construction of RR-7727
      // (Acary & Cadoux, equation (28): `w = b(t_{k+1}) - (I - e_k e_k^T)
      // g_k`) transcribed to the displacement-level incremental problem of
      // the library. The kinematic equation of the solver is `B_t du + w_t +
      // E s = wt` (`wt` the kinematic variable, `E s` the de Saxce term),
      // which must reproduce the clearance and the slip at the corrected
      // displacement: clearance `gaps[i] - n.du` (the gap at the current
      // estimate minus the displacement along the normal), slip
      // `slips[i] + t.du` (the slip since the beginning of the time step at
      // the current estimate plus its increment). With the rows above this
      // reads: normal block `gaps[i]` -- the rigid body bias `b(t_{k+1})`,
      // the normal part of the previous gap `g_k` being annihilated by the
      // tangent plane projection `I - e_k e_k^T` -- and tangential block
      // `mu (slips[i] . t_j)`: the previous gap projected on the tangent
      // plane, `(I - e_k e_k^T) g_k`, is the stick reference of the slip,
      // which the library encodes by measuring the slip from the reference
      // displacements (`initializeFrictionState`), so the tangential block
      // is the current gap minus that reference, rescaled by mu like the
      // tangential rows. The projection of the slip uses the tangent basis
      // of the rows, the normal of the current estimate: the slip reference
      // normal of RR-7727 (`e_k`) is the normal of the reference
      // configuration, the updated Lagrangian approximation of the library
      // (the normals are refreshed at each Newton iteration)
      w_t[i * d + 0] = gaps[i];
      for (int j = 1; j != d; ++j) {
        const auto& t = (j == 1) ? t1 : t2;
        auto s = real{};
        for (int k = 0; k != d; ++k) {
          s += slips[i][k] * t[k];
        }
        w_t[i * d + j] = mu * s;
      }
    }
    return true;
  }  // end of RigidBodyUnilateralContact::buildInteriorPointContactRows

  mfem::Vector RigidBodyUnilateralContact::computeContactReaction(
      const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    mfem::Vector reaction(this->mesh_dimension);
    // mfem::Vector(int) does not initialize its entries
    reaction = 0.;
    // the reduced SOCCP (scope 2): no row is exposed, the multipliers do
    // not exist, and the contact reaction is the action of the body on the
    // structure assembled from the resolved forces: the normal reaction
    // pushes the node away from the body (-P n_r) and the friction force is
    // the stored tangential force, opposite to the slip
    if (this->hasInteriorPointContactResolution()) {
      const auto dim = this->mesh_dimension;
      const auto n_t = dim - 1;
      const auto n_rows = this->candidate_matrix->Height();
      if ((this->ip_contact_normal_forces.Size() != n_rows) ||
          (this->ip_contact_friction_forces.Size() != n_rows * n_t)) {
        return reaction;
      }
      for (int r = 0; r != n_rows; ++r) {
        const auto P = this->ip_contact_normal_forces[r];
        const auto& n_r = this->row_normals[r];
        for (int d = 0; d != dim; ++d) {
          reaction[d] -= P * n_r[d];
        }
        mfem::Vector t1(dim), t2(dim);
        computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
        for (std::size_t k = 0; k < n_t; ++k) {
          const auto Tk =
              this->ip_contact_friction_forces[static_cast<std::size_t>(r) *
                                                   n_t +
                                               k];
          const auto& t = (k == 0) ? t1 : t2;
          for (int d = 0; d != dim; ++d) {
            reaction[d] += Tk * t[d];
          }
        }
      }
      return reaction;
    }
    if (this->constraint_matrix == nullptr) {
      return reaction;
    }
    const auto n_rows = this->candidate_matrix->Height();
    if ((this->exposed_normal_rows.size() !=
         static_cast<std::size_t>(n_rows)) ||
        (this->exposed_tangential_rows.size() !=
         static_cast<std::size_t>(n_rows))) {
      return reaction;
    }
    // the exposed rows, whose multipliers are conjugate to the raw rows: the
    // physical force carried by a row is its multiplier multiplied by the
    // norm of the row, the rows being equilibrated by their norm, see
    // ConstrainedNewtonSolver::getLagrangeMultipliers
    const auto& B = *this->constraint_matrix;
    const auto row_norm = [&B](const int j) noexcept {
      auto s = real{};
      for (int k = 0; k != B.RowSize(j); ++k) {
        const auto v = B.GetRowEntries(j)[k];
        s += v * v;
      }
      return std::sqrt(s);
    };
    const auto has_state =
        this->hasFriction() &&
        (this->row_semi_multipliers.size() ==
         static_cast<std::size_t>(n_rows)) &&
        (this->sticking_rows.size() == static_cast<std::size_t>(n_rows));
    const auto mu = this->friction_coefficient;
    const auto n_tan = this->mesh_dimension - 1;
    for (int r = 0; r != n_rows; ++r) {
      const auto exposed = this->exposed_normal_rows[r];
      if ((exposed < 0) || (exposed >= row_multipliers.Size())) {
        // open or withheld node: no reaction
        continue;
      }
      const auto normal_force = row_norm(exposed) * row_multipliers[exposed];
      if (normal_force <= real{}) {
        continue;
      }
      const auto& n_r = this->row_normals[r];
      for (int d = 0; d != this->mesh_dimension; ++d) {
        reaction[d] += normal_force * n_r[d];
      }
      if (this->hasInteriorPointFriction()) {
        // the interior point resolution: the friction force of the node is
        // the state of the resolution, T in the tangent basis. It enters the
        // accumulation as its conjugate, -T_spatial: the physical reaction
        // of the rigid body on the structure is the opposite of the
        // accumulated terms, as for the augmented Lagrangian route
        if ((static_cast<std::size_t>(r) < this->ipf_cone_radii.Size()) &&
            (this->ipf_cone_radii[r] > 0.0)) {
          const auto dim = this->mesh_dimension;
          const auto n_t = dim - 1;
          mfem::Vector t1(dim), t2(dim);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          for (std::size_t k = 0; k < n_t; ++k) {
            const auto Tk =
                this->ipf_friction_forces[static_cast<std::size_t>(r) * n_t +
                                          k];
            const auto& t = (k == 0) ? t1 : t2;
            for (int d = 0; d != dim; ++d) {
              reaction[d] -= Tk * t[d];
            }
          }
        }
      } else if (has_state && (this->sticking_rows[r] != 0)) {
        // the friction force of a sticking node is the tangential constraint
        // force carried by its tangential rows
        if (this->exposed_tangential_rows[r] >= 0) {
          mfem::Vector t1(this->mesh_dimension), t2(this->mesh_dimension);
          computeTangentBasis(this->row_normals[r], this->mesh_dimension, t1, t2);
          for (int k = 0; k != n_tan; ++k) {
            const auto tr = this->getExposedTangentRow(r, k);
            if ((tr < 0) || (tr >= row_multipliers.Size())) {
              continue;
            }
            const auto& t = (k == 0) ? t1 : t2;
            const auto tangential_force = row_norm(tr) * row_multipliers[tr];
            for (int d = 0; d != this->mesh_dimension; ++d) {
              reaction[d] += tangential_force * t[d];
            }
          }
        }
      } else if (has_state) {
        // the friction force of a slipping node is the saturated load
        // mu P tau, tau = h/|h| the slip direction at the current estimate of
        // the unknowns, see addFrictionContribution
        auto tau = mfem::Vector(this->mesh_dimension);
        auto discarded = mfem::Vector{};
        if (this->computeSlipDirection(r, u, tau, discarded) != real{}) {
          reaction.Add(mu * normal_force, tau);
        }
      }
    }
    // the terms accumulated above are the forces conjugate to the residual
    // of the coupled system: the residual at the solution belongs to the
    // range of C^T, r = -C^T lambda
    // (ConstrainedNewtonSolver::getLagrangeMultipliers), the friction load
    // enters the residual as +mu P tau (addFrictionContribution) and the
    // row normals point from the structure into the rigid body
    // (buildCandidateRows, the orientation is chosen so that the initial gap
    // is positive): the force exerted by the rigid body on the structure is
    // the opposite of the accumulated conjugate forces, as checked against
    // the reactions recorded from the Cast3M test case Coulomb3D, see
    // tests/mechanics/Cast3MCoulomb3DTest.cxx
    reaction *= -1.0;
    return reaction;
  }  // end of RigidBodyUnilateralContact::computeContactReaction

  RigidBodyUnilateralContact::~RigidBodyUnilateralContact() = default;

}  // end of namespace mfem_mgis
