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
#include <string>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/fe.hpp>
#include <mfem/fem/eltrans.hpp>
#include <mfem/fem/intrules.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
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
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief tolerance on the gap `n_r,i . u_i - g_i(t)` used to decide
     * whether a node of the contacted boundary belongs to the active set
     */
    constexpr const auto gap_tolerance = real{1e-10};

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
                "parameters of the model");
    validator.validate(ctx, params) | or_raise;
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
    const auto [model, model_parameters] =
        extractFactoryArgument(throwing, fm);
    if (model != "Coulomb") {
      raise("invalid friction model '" + model + "': expected 'Coulomb'");
    }
    // the friction resolution method is selected by the optional Method
    // parameter of the model dictionary, AugmentedLagrangian by default
    auto method = std::string{"AugmentedLagrangian"};
    auto coefficient = real{};
    auto augmentation = real{};
    auto friction_acceleration = std::string{"UAnderson"};
    auto uzawa_tolerance = real{1e-9};
    auto coefficient_found = false;
    auto augmentation_found = false;
    auto acceleration_found = false;
    auto anderson_found = false;
    auto acceleration_params_found = false;
    auto uzawa_tolerance_found = false;
    for (const auto& [name, value] : model_parameters) {
      if (name == "Method") {
        if (!is<std::string>(value)) {
          raise("the Method parameter of the friction model '" + model +
                "' must be a string");
        }
        method = get<std::string>(throwing, model_parameters, "Method");
        if (method != "AugmentedLagrangian") {
          raise("invalid friction method '" + method +
                "': expected 'AugmentedLagrangian'");
        }
      } else if (name == "FrictionCoefficient") {
        if (!is<real>(value)) {
          raise("the FrictionCoefficient parameter must be a real");
        }
        coefficient =
            get<real>(throwing, model_parameters, "FrictionCoefficient");
        if (coefficient <= 0.0) {
          raise(
              "the FrictionCoefficient parameter must be strictly positive");
        }
        coefficient_found = true;
      } else if (name == "AugmentationParameter") {
        if (!is<real>(value)) {
          raise("the AugmentationParameter parameter must be a real");
        }
        augmentation =
            get<real>(throwing, model_parameters, "AugmentationParameter");
        if (augmentation <= 0.0) {
          raise(
              "the AugmentationParameter parameter must be strictly positive");
        }
        augmentation_found = true;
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
            "None",   "CrossSecant", "UAnderson",    "Steffensen",
            "Secant", "AlternateSecant", "Alternate2Delta", "AlternateDelta2",
            "CrossedDelta2", "Crossed2Delta", "IronsTuck", "Castem"};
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
          raise("the " + name +
                " parameter of the friction model '" + model +
                "' must be an integer");
        }
        const auto n = get<real>(throwing, model_parameters, name);
        if (n < 1.0 || n != std::floor(n)) {
          raise("the " + name +
                " parameter of the friction model '" + model +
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
          raise("the " + name +
                " parameter of the friction model '" + model +
                "' must be an integer");
        }
        const auto n = get<real>(throwing, model_parameters, name);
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
        // parameters, and is only meaningful when an acceleration algorithm is
        // selected, checked below
        if (!is<real>(value)) {
          raise("the AccelerationEpsilon parameter of the friction model '" +
                model + "' must be a real");
        }
        const auto e =
            get<real>(throwing, model_parameters, "AccelerationEpsilon");
        if (e <= 0.0) {
          raise(
              "the AccelerationEpsilon parameter must be strictly positive");
        }
        acceleration_params_found = true;
      } else if (name == "UzawaTolerance") {
        // the relative tolerance on the motion of the lagged semi-multipliers
        // of the outer Uzawa iteration of the augmented Lagrangian method: it
        // is a strictly positive real
        if (!is<real>(value)) {
          raise("the UzawaTolerance parameter of the friction model '" +
                model + "' must be a real");
        }
        const auto t = get<real>(throwing, model_parameters, "UzawaTolerance");
        if (t <= 0.0) {
          raise("the UzawaTolerance parameter must be strictly positive");
        }
        uzawa_tolerance = t;
        uzawa_tolerance_found = true;
      } else {
        raise("unknown parameter '" + name + "' of the friction model '" +
              model + "': expected 'Method', 'FrictionCoefficient', "
              "'AugmentationParameter', 'Acceleration', 'AndersonMethodOrder', "
              "'AndersonAlternance', 'AccelerationTrigger', "
              "'AccelerationPeriod', 'AccelerationEpsilon' or 'UzawaTolerance'"
        );
      }
    }
    if (!coefficient_found) {
      raise(
          "the Coulomb friction model requires the FrictionCoefficient "
          "parameter");
    }
    // the augmented Lagrangian friction law requires the augmentation
    // parameter, which sets the rate of the fixed-point iteration on the
    // friction semi-multiplier, see the class documentation
    if (!augmentation_found) {
      raise(
          "the AugmentedLagrangian friction resolution method requires the "
          "AugmentationParameter parameter");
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
          "meaningful for the acceleration algorithms of the AugmentedLagrangian "
          "friction resolution method");
    }
    // commit on success: the members are assigned and the acceleration
    // algorithm created only when the whole dictionary is valid
    this->friction_model = model;
    this->friction_coefficient = coefficient;
    this->friction_method = method;
    this->augmentation_parameter = augmentation;
    this->friction_acceleration = friction_acceleration;
    this->uzawa_tolerance = uzawa_tolerance;
    // the fixed-point acceleration algorithm is created when an acceleration
    // is selected; it reads its own parameters from the friction model
    // dictionary. Note that uzawa_tolerance_found is only meaningful with an
    // acceleration: it sets the convergence criterion of the accelerated outer
    // iteration
    static_cast<void>(uzawa_tolerance_found);
    if (friction_acceleration != "None") {
      this->acceleration =
          make_acceleration_algorithm(friction_acceleration, model_parameters);
    } else {
      this->acceleration.reset();
    }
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

  bool RigidBodyUnilateralContact::buildCandidateRows(
      Context& ctx, const bool orient) {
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
        if (std::abs(n_r[d]) > 1e-10) {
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
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::refreshContactNormals: the normal "
              "of the rigid body outer surface vanishes at one of the "
              "contacted boundary nodes");
          return false;
        }
        const Point<2> nr = this->row_sigmas[r] * n / n_norm;
        for (int d = 0; d != 2; ++d) {
          n_r[d] = nr[d];
        }
      } else {
        const Point<3> x3 = tfel::math::makeTVector3D(x[0], x[1], x[2]);
        const Point<3> n = this->rigid_body->normal(x3, this->current_time);
        const auto n_norm = tfel::math::norm(n);
        if (!std::isfinite(n_norm) ||
            (tfel::math::ieee754::fpclassify(n_norm) == FP_ZERO)) {
          std::ignore = ctx.registerErrorMessage(
              "RigidBodyUnilateralContact::refreshContactNormals: the normal "
              "of the rigid body outer surface vanishes at one of the "
              "contacted boundary nodes");
          return false;
        }
        const Point<3> nr = this->row_sigmas[r] * n / n_norm;
        for (int d = 0; d != 3; ++d) {
          n_r[d] = nr[d];
        }
      }
      new_row_normals[r] = n_r;
      for (int d = 0; d != this->mesh_dimension; ++d) {
        // the components of the unit normal which are only round-off errors
        // are dropped, as in buildCandidateRows
        if (std::abs(n_r[d]) > 1e-10) {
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
      Context& ctx, const real t, const std::vector<real>& row_sigmas,
      std::vector<real>& row_gaps_out) noexcept {
    if (!this->rigid_body) {
      return true;
    }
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
      row_gaps_out[r] = -this->row_scales[r] * row_sigmas[r] * d;
    }
    return true;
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
      Context& ctx, const mfem::Vector& u, std::vector<real>& distances,
      real& normal_change) noexcept {
    // the distances and the normals at the deformed position of the nodes
    // are computed first, so that the candidate rows and the row gaps are
    // left unchanged on failure, see the A33 audit finding
    distances.clear();
    distances.reserve(this->row_dofs.size());
    auto new_normals = std::vector<mfem::Vector>{};
    new_normals.reserve(this->row_dofs.size());
    normal_change = real{};
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      const auto& dofs = this->row_dofs[r];
      auto d = real{};
      auto n_r = mfem::Vector(this->mesh_dimension);
      if (this->mesh_dimension == 2) {
        const auto& x = this->row_coordinates[r];
        const auto x2 = tfel::math::makeTVector2D(
            x[0] + u[dofs[0]], x[1] + u[dofs[1]]);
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
            "distance to the rigid body outer surface is not finite at one of "
            "the contacted boundary nodes");
        return false;
      }
      distances.push_back(d);
      new_normals.push_back(std::move(n_r));
      for (int k = 0; k != this->mesh_dimension; ++k) {
        normal_change = std::max(
            normal_change,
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
        if (std::abs(new_normals[r][k]) > 1e-10) {
          new_candidate_matrix->Add(
              r, this->row_dofs[r][k],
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
      const auto gap = -this->row_sigmas[r] * distances[r];
      this->row_gaps[r] = this->gap_work[r] + this->row_scales[r] * gap;
    }
    return true;
  }  // end of RigidBodyUnilateralContact::refreshRowGeometry

  std::optional<bool> RigidBodyUnilateralContact::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    try {
      // the augmented-Lagrangian friction path does not use the active set:
      // the normal contact is the external load of the clamp of the augmented
      // pressure (addFrictionContribution), the exposed rows are empty (see
      // rebuildExposedData) and the membership must not change, else the
      // active-set loop would iterate forever on a status that drives nothing
      // (and the row multipliers passed by the solver are empty). The
      // frictionless path updates the active set as usual below.
      if (this->hasFriction()) {
        return false;
      }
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
      // the rows frozen by the chatter treatment (order-2 cycling of the
      // contact status at the marginal friction front, see releaseTensileRows)
      // are not reactivated: their status is settled
      const auto freeze_frozen =
          this->hasFriction() &&
          this->row_frozen.size() == this->active_rows.size();
      if (this->small_strain) {
        // the gap is measured at the reference position of the nodes: a node
        // belongs to the active set as soon as the constraint is violated
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          const auto penetration =
              (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
          if ((!this->active_rows[r]) &&
              !(freeze_frozen && this->row_frozen[r]) &&
              (penetration > gap_tolerance * umax)) {
            this->active_rows[r] = 1;
            // the friction state of the node is kept: a node which leaves
            // the contact and comes back during the same time step has just
            // been in contact, and resetting its semi-multiplier would break
            // the continuity of the friction force and the contact iteration
            // would chatter between the release and the reactivation. The
            // friction state of the nodes which are not in contact at the
            // beginning of the resolution is reset, see
            // initializeFrictionState
            changed = true;
          }
        }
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
        if (!this->refreshRowGeometry(ctx, u, distances, normal_change)) {
          return std::nullopt;
        }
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
                       100 * std::numeric_limits<real>::epsilon() * position);
          if ((!this->active_rows[r]) &&
              !(freeze_frozen && this->row_frozen[r]) && (gap < -tolerance)) {
            this->active_rows[r] = 1;
            // the friction state of the node is kept: a node which leaves
            // the contact and comes back during the same time step has just
            // been in contact, and resetting its semi-multiplier would break
            // the continuity of the friction force and the contact iteration
            // would chatter between the release and the reactivation. The
            // friction state of the nodes which are not in contact at the
            // beginning of the resolution is reset, see
            // initializeFrictionState
            changed = true;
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
        auto normal_settled =
            (normal_change <=
             std::max(gap_tolerance * umax,
                      stagnation_position_tolerance * max_position));
        normal_settled =
            normal_settled ||
            ((normal_change <= stagnation_tolerance * umax) &&
             (normal_change >= this->previous_normal_change));
        this->previous_normal_change =
            (changed || this->has_released_rows)
                ? std::numeric_limits<real>::infinity()
                : normal_change;
        this->has_released_rows = false;
        changed |= !gap_settled;
        changed |= !normal_settled;
      }
      if (changed) {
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
    try {
      // under the small strain hypothesis the gap is measured at the reference
      // position of the nodes: the rows of the constraint are constant with
      // respect to the unknowns and there is nothing to refresh. The rigid
      // body may be undefined: the rows are then empty or frozen, see
      // updateConstraintValue
      if (this->small_strain || !this->rigid_body.has_value()) {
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
      if (!this->refreshRowGeometry(ctx, u, distances, normal_change)) {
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
      // Chatter treatment of the marginal friction front: the rows whose
      // contact status cycles with order 2 are detected and frozen. A node
      // exactly at the Coulomb bound can make the active-set iteration
      // oscillate between the release (its normal multiplier goes tensile
      // under the saturated friction traction) and the reactivation (it
      // penetrates again), an order-2 limit cycle which the outer iteration
      // never settles. A frozen row keeps its current status (the release and
      // the reactivation tests are skipped for it): a conservative safety
      // net. Under the augmented-Lagrangian normal contact the friction path
      // exposes no active-set rows, so this detection is inert there and the
      // treatment is applied to the stick/slip front instead. Gated to the
      // friction contacts.
      if (this->hasFriction() &&
          this->row_frozen.size() == this->active_rows.size()) {
        for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
          const auto cur = this->active_rows[r];
          if (cur != this->row_active_prev[r] &&
              this->row_active_prev[r] != this->row_active_prev2[r]) {
            this->row_frozen[r] = 1;
          }
          this->row_active_prev2[r] = this->row_active_prev[r];
          this->row_active_prev[r] = cur;
        }
      }
      auto j = 0;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        if (this->hasFriction() &&
            this->row_frozen.size() == this->active_rows.size() &&
            this->row_frozen[r]) {
          ++j;
          continue;
        }
        if (row_multipliers[j] * this->row_scales[r] < -tolerance) {
          this->active_rows[r] = 0;
          changed = true;
        }
        ++j;
      }
      this->has_released_rows = changed;
      if (changed) {
        this->rebuildExposedData();
      }
      return changed;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return std::nullopt;
    }
  }  // end of RigidBodyUnilateralContact::releaseTensileRows

  void RigidBodyUnilateralContact::accumulateCurvatureHessian(
      mfem::SparseMatrix& hessian, const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    // the curvature term is a feature of the finite strain hypothesis: under
    // the small strain hypothesis the gap is measured at the reference
    // position of the nodes, the rows of the constraint are constant with
    // respect to the unknowns and their curvature vanishes
    if (this->small_strain || !this->rigid_body.has_value()) {
      return;
    }
    const auto n_rows = this->constraint_matrix->Height();
    // the multipliers are given in the order of the exposed rows, which the
    // active rows describe in the candidate row order, see rebuildExposedData
    if ((n_rows == 0) || (row_multipliers.Size() != n_rows)) {
      return;
    }
    auto j = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      const auto lambda = row_multipliers[j];
      ++j;
      // the residual of the row reads c_r(u) = h_r sigma_r d(x_r + u_r, t):
      // its Hessian with respect to the unknowns is h_r sigma_r Hess d(x_r +
      // u_r, t), the curvature of the outer surface at the deformed position
      // of the node, weighted by the scale, the orientation factor and the
      // multiplier of the row
      const auto weight = lambda * this->row_scales[r] * this->row_sigmas[r];
      if (weight == real{}) {
        continue;
      }
      const auto& dofs = this->row_dofs[r];
      const auto& x = this->row_coordinates[r];
      if (this->mesh_dimension == 2) {
        const auto x2 = tfel::math::makeTVector2D(
            x[0] + u[dofs[0]], x[1] + u[dofs[1]]);
        const auto hess =
            this->rigid_body->distanceHessian(x2, this->current_time);
        // the bodies which do not provide the curvature of the signed
        // distance contribute nothing: the linearization is then incomplete,
        // quasi-Newton, the contact normal still following the deformed
        // position of the nodes
        if (!hess.has_value()) {
          continue;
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
          continue;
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
    }
  }  // end of RigidBodyUnilateralContact::accumulateCurvatureHessian

  void RigidBodyUnilateralContact::rebuildExposedData() {
    const auto width = this->candidate_matrix->Width();
    // the augmented-Lagrangian friction path exposes no row: the normal
    // contact is the external AL load assembled by addFrictionContribution,
    // not an active-set equality, so there is no row to expose and no right-
    // hand side to fill. The frictionless path exposes the active rows as
    // usual below.
    if (this->hasFriction()) {
      this->constraint_matrix =
          std::make_unique<mfem::SparseMatrix>(0, width);
      this->constraint_rhs.SetSize(0);
      this->row_starts.DeleteAll();
      this->row_starts.Append(0);
      this->exposed_normal_rows.assign(this->active_rows.size(), -1);
      this->exposed_candidate_rows.clear();
      return;
    }
    auto n_active = 0;
    for (const auto a : this->active_rows) {
      n_active += a;
    }
    this->constraint_matrix =
        std::make_unique<mfem::SparseMatrix>(n_active, width);
    this->constraint_rhs.SetSize(n_active);
    this->row_starts.DeleteAll();
    this->row_starts.Append(0);
    // the exposed rows are the active rows, one normal row per active node,
    // ordered as the candidate rows: the mappings below are used by the
    // friction law, which associates the normal force of an exposed row with
    // the state of its candidate row
    this->exposed_normal_rows.assign(this->active_rows.size(), -1);
    this->exposed_candidate_rows.resize(n_active);
    auto new_row = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
        this->constraint_matrix->Add(
            new_row, this->candidate_matrix->GetRowColumns(r)[j],
            this->candidate_matrix->GetRowEntries(r)[j]);
      }
      this->exposed_normal_rows[r] = new_row;
      this->exposed_candidate_rows[new_row] = r;
      // each node defines a block of the exposed constraint matrix
      this->row_starts.Append(++new_row);
    }
    this->constraint_matrix->Finalize();
    this->fillExposedRHS();
  }  // end of rebuildExposedData

  void RigidBodyUnilateralContact::revert() {
    // the active set, the row gaps and the cached time computed during the
    // discarded resolution are dropped: updateActiveSet is monotone and would
    // otherwise carry the rows activated by an overshoot into the retry. The
    // active set of the beginning of the time step is restored, as the
    // structure may not be in equilibrium without the contact. The row gaps
    // are recomputed by updateConstraintValue during the next resolution, see
    // the H3 audit finding
    this->active_rows = this->saved_active_rows;
    for (auto& g : this->row_gaps) {
      g = 0.0;
    }
    this->current_time = 0.0;
    this->rebuildExposedData();
  }  // end of revert

  void RigidBodyUnilateralContact::update() {
    this->saved_active_rows = this->active_rows;
  }  // end of update

  void RigidBodyUnilateralContact::fillExposedRHS() noexcept {
    auto j = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (this->active_rows[r]) {
        this->constraint_rhs[j++] = this->row_gaps[r];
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

  const mfem::SparseMatrix*
  RigidBodyUnilateralContact::getCandidateConstraintMatrix() const noexcept {
    return this->candidate_matrix.get();
  }  // end of getCandidateConstraintMatrix

  mfem::Vector RigidBodyUnilateralContact::computeSlip(
      int r, const mfem::Vector& u) const {
    // the slip is the tangential component, with respect to the contact
    // normal at the deformed position of the node, of the displacement since
    // the beginning of the time step, see the class documentation and the
    // incremental formulation of the Coulomb law, R5.03.52
    auto s = mfem::Vector(this->mesh_dimension);
    const auto& dofs = this->row_dofs[r];
    const auto& u_ref = this->row_reference_displacements[r];
    const auto& n_r = this->row_normals[r];
    auto sn = real{};
    for (int d = 0; d != this->mesh_dimension; ++d) {
      s[d] = u[dofs[d]] - u_ref[d];
      sn += s[d] * n_r[d];
    }
    // s <- s - (s . n_r) n_r: the normal component is removed, the contact
    // normal being unit
    for (int d = 0; d != this->mesh_dimension; ++d) {
      s[d] -= sn * n_r[d];
    }
    return s;
  }  // end of RigidBodyUnilateralContact::computeSlip

  bool RigidBodyUnilateralContact::initializeFrictionState(
      Context& ctx, const mfem::Vector& u0) noexcept {
    try {
      // the friction state is not initialized when the rigid body is not
      // defined: the candidate rows are then empty
      const auto n_rows = this->candidate_matrix->Height();
      this->row_reference_displacements.resize(n_rows);
      this->row_semi_multipliers.resize(n_rows);
      this->row_slip_directions.resize(n_rows);
      this->sticking_rows.assign(n_rows, 1);
      // the contact-status cycling detection is reset at the beginning of the
      // resolution (chatter treatment of the marginal friction front)
      this->row_active_prev.assign(n_rows, 0);
      this->row_active_prev2.assign(n_rows, 0);
      this->row_frozen.assign(n_rows, 0);
      // augmented-Lagrangian normal contact state of the friction path: the
      // lagged normal reaction is reset (the outer Uzawa iteration rebuilds
      // it from the penetration) and the normal penalty is initialised from
      // the augmentation parameter
      this->row_al_normal_reactions.assign(n_rows, 0.0);
      this->row_al_normal_penalty.assign(n_rows, this->augmentation_parameter);
      for (int r = 0; r != n_rows; ++r) {
        this->row_reference_displacements[r].SetSize(this->mesh_dimension);
        this->row_semi_multipliers[r].SetSize(this->mesh_dimension);
        this->row_slip_directions[r].SetSize(this->mesh_dimension);
        this->row_slip_directions[r] = 0.0;
        const auto& dofs = this->row_dofs[r];
        for (int d = 0; d != this->mesh_dimension; ++d) {
          this->row_reference_displacements[r][d] = u0[dofs[d]];
        }
        // the semi-multiplier of a node which is not in contact is reset: a
        // node which leaves the contact and comes back has no friction
        // history. The semi-multipliers of the nodes which are in contact are
        // kept, as a good initial guess of the friction state of the new time
        // step, like the multipliers of the constraints enforced by Lagrange
        // multipliers
        if (!this->active_rows[r]) {
          this->row_semi_multipliers[r] = 0.0;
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
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::initializeFrictionState

  bool RigidBodyUnilateralContact::updateFrictionState(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector&,
      const real,
      const real,
      bool& changed) noexcept {
    try {
      // the friction state does not modify the exposed rows: the friction
      // force is an external load added to the residual, see
      // addFrictionContribution
      changed = false;
      if (!this->hasFriction()) {
        return true;
      }
      // the friction state is not initialized: nothing to update
      if (this->row_semi_multipliers.size() !=
          this->candidate_matrix->Height()) {
        return true;
      }
      const auto rho = this->augmentation_parameter;
      const auto n_rows = this->candidate_matrix->Height();
      const auto dim = this->mesh_dimension;
      // relative tolerance on the motion of the semi-multipliers: the outer
      // iteration converges when they stop moving, within this tolerance
      const auto multiplier_tolerance = this->uzawa_tolerance;
      // the outer update counter drives the acceleration trigger and is reset
      // at the beginning of each resolution, see initializeFrictionState
      ++this->al_outer_iteration;
      // the lagged semi-multipliers and the return-mapped semi-multipliers,
      // flattened over the candidate rows: the fixed-point acceleration
      // operates on the whole state, with a layout stable under active-set
      // changes. The acceleration is the UAnderson algorithm by default: the
      // outer Uzawa iteration converges geometrically and slowly at the
      // marginal friction front, and extrapolates the sequence of lagged
      // semi-multipliers toward its fixed point, cutting the number of external
      // solves, see the class documentation and R5.03.52
      mfem::Vector al_lambda(n_rows * dim);
      mfem::Vector al_lambda_new(n_rows * dim);
      auto moved = false;
      // the row values h n_r . u give the penetration of each candidate row
      // at the solution provided by the last internal solve: the augmented
      // normal pressure r_hat_n = lambda_n + eps_n pen is evaluated here, its
      // clamp sets the contact state of the tangential law, and the normal
      // reaction is updated by the return mapping (the augmented-Lagrangian
      // normal contact of the friction path)
      this->gap_work.SetSize(n_rows);
      this->candidate_matrix->Mult(u, this->gap_work);
      for (int r = 0; r != n_rows; ++r) {
        auto& lambda = this->row_semi_multipliers[r];
        for (int d = 0; d != dim; ++d) {
          al_lambda[r * dim + d] = lambda[d];
        }
        // the augmented normal pressure and the contact state of the
        // augmented-Lagrangian normal contact: the node is in contact when
        // the clamped augmented pressure is positive (no active-set row). The
        // normal reaction is updated by the return mapping lambda_n <-
        // max(0, lambda_n + eps_n pen); the fixed point of the outer Uzawa
        // iteration is the closed gap (pen = 0) and the contact force.
        const auto pen =
            (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
        const auto eps_n = this->row_al_normal_penalty[r];
        const auto r_hat_n = this->row_al_normal_reactions[r] + eps_n * pen;
        this->row_al_normal_reactions[r] = std::max(r_hat_n, real{});
        if (r_hat_n <= real{}) {
          // open node: no contact, no friction; its semi-multiplier is kept
          // (a fixed point of the map)
          for (int d = 0; d != dim; ++d) {
            al_lambda_new[r * dim + d] = lambda[d];
          }
          continue;
        }
        const auto s = this->computeSlip(r, u);
        // the augmented tangential semi-multiplier reads h = Lambda +
        // rho_t_bar s and the semi-multiplier is updated by its projection
        // onto the unit ball, Lambda <- Proj(h): this is the fixed point of
        // the augmented Lagrangian iteration, which converges to the exact
        // Coulomb solution, stick being enforced by the vanishing of the slip
        // and slip by the saturation of the friction force at the Coulomb
        // bound, opposite to the slip, see the class documentation and
        // R5.03.52
        auto h = s;
        h *= rho;
        h += lambda;
        const auto h_norm = h.Norml2();
        const auto sticks = h_norm <= 1.0;
        if (!sticks) {
          // the node slips: the slip direction tau = h / |h| is recorded and
          // frozen during the next internal solve, where the friction force
          // reads mu P tau: in two space dimensions the tangent plane is
          // spanned by the slip direction, so that the saturated friction
          // force is a constant load whose direction does not depend on the
          // unknowns; evaluating it at each Newton iteration would make the
          // force discontinuous when the augmented semi-multiplier crosses
          // zero and the Newton iteration would chatter between the stick and
          // the slip state, see the class documentation
          auto& tau = this->row_slip_directions[r];
          tau = h;
          tau *= 1.0 / h_norm;
        }
        if (h_norm > 1.0) {
          h *= 1.0 / h_norm;
        }
        // detect the motion of the semi-multipliers across the updates
        auto max_diff = real{};
        auto max_abs = real{1.0};
        for (int d = 0; d != dim; ++d) {
          max_diff = std::max(max_diff, std::abs(h[d] - lambda[d]));
          max_abs = std::max(max_abs, std::abs(h[d]));
          al_lambda_new[r * dim + d] = h[d];
        }
        if (max_diff > multiplier_tolerance * max_abs) {
          moved = true;
        }
        // the stick state is decided here, at the active-set iteration: the
        // node sticks when |h| <= 1, where h is the augmented semi-multiplier
        // of the solution provided by the last internal solve. The state is
        // frozen during the next internal solve, where the friction force is
        // a smooth function of the unknowns
        this->sticking_rows[r] = sticks ? 1 : 0;
      }
      // the lagged semi-multipliers of the next internal solve: the
      // accelerated semi-multipliers when an acceleration is selected and the
      // iteration still moves, the return-mapped semi-multipliers otherwise.
      // The return-mapped semi-multipliers lie within the Coulomb ball by
      // construction, while the accelerated semi-multipliers are an affine
      // combination and may lie outside it: they are a pure iteration device,
      // projected back by the return mapping of the next update. When the
      // iteration has settled, the return-mapped semi-multipliers are stored,
      // so that the friction force read by the user lies within the bound
      if (this->acceleration && moved) {
        mfem::Vector al_lambda_acc(n_rows * dim);
        this->acceleration->execute(al_lambda, al_lambda_new, al_lambda_acc,
                                    this->al_outer_iteration);
        for (int r = 0; r != n_rows; ++r) {
          for (int d = 0; d != dim; ++d) {
            this->row_semi_multipliers[r][d] = al_lambda_acc[r * dim + d];
          }
        }
      } else {
        for (int r = 0; r != n_rows; ++r) {
          for (int d = 0; d != dim; ++d) {
            this->row_semi_multipliers[r][d] = al_lambda_new[r * dim + d];
          }
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of RigidBodyUnilateralContact::updateFrictionState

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
      // the friction state is not initialized: no friction force
      if (this->row_semi_multipliers.size() !=
          this->candidate_matrix->Height()) {
        return true;
      }
      const auto mu = this->friction_coefficient;
      const auto rho = this->augmentation_parameter;
      // the augmented-Lagrangian normal contact of the friction path exposes
      // no row: the normal traction is the clamp of the augmented pressure
      // r_n = max(0, lambda_n + eps_n pen), computed for every candidate row
      // from the row values h n_r . u, and it sets the friction bound of the
      // tangential law. The lagged normal reaction lambda_n and the normal
      // penalty eps_n are updated by the outer Uzawa iteration, see
      // updateFrictionState.
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto& n_r = this->row_normals[r];
        const auto& dofs = this->row_dofs[r];
        const auto& lambda = this->row_semi_multipliers[r];
        // the penetration (positive = penetrating) and the augmented normal
        // pressure r_hat_n = lambda_n + eps_n pen, clamped (open when <= 0)
        const auto pen =
            (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
        const auto eps_n = this->row_al_normal_penalty[r];
        const auto r_hat_n = this->row_al_normal_reactions[r] + eps_n * pen;
        if (r_hat_n <= real{}) {
          // open node: no normal traction and no friction
          continue;
        }
        // active contact: the normal traction is the augmented pressure r_n.
        // It enters the residual along the contact normal; its clamp tangent
        // is eps_n n_r (x) n_r (d r_n / d pen = eps_n when active, and
        // d pen / d u = n_r because the candidate row is row_scales n_r and
        // the row scale cancels in the penetration)
        for (int d = 0; d != this->mesh_dimension; ++d) {
          residual[dofs[d]] += r_hat_n * n_r[d];
          for (int e = 0; e != this->mesh_dimension; ++e) {
            if (eps_n != real{}) {
              jacobian.Add(dofs[d], dofs[e], eps_n * n_r[d] * n_r[e]);
            }
          }
        }
        // the friction bound is the normal reaction r_n
        const auto bound = mu * r_hat_n;
        // the stick state is frozen for the whole internal solve, see
        // updateFrictionState: a sticking node exposes the friction force
        // mu P h, h = Lambda + rho_t_bar s the augmented tangential
        // semi-multiplier at the current estimate of the unknowns, which is
        // an affine function of the unknowns and converges to the stick force
        // mu P Lambda; a slipping node exposes mu P tau, tau the slip
        // direction frozen at the last active-set iteration: the force is a
        // constant load during the internal solve, which saturates at the
        // Coulomb bound and opposes the slip, see the class documentation and
        // R5.03.52
        const auto sticks = this->sticking_rows[r] != 0;
        auto f = mfem::Vector(this->mesh_dimension);
        if (sticks) {
          const auto s = this->computeSlip(r, u);
          f = s;
          f *= rho;
          f += lambda;
        } else {
          const auto& tau = this->row_slip_directions[r];
          if (tau.Norml2() == real{}) {
            // the slip direction is not known yet: the node has just entered
            // the slip state and the friction force is set to zero for one
            // internal solve
            continue;
          }
          f = tau;
        }
        for (int d = 0; d != this->mesh_dimension; ++d) {
          residual[dofs[d]] += bound * f[d];
        }
        // the consistent tangent of the friction force, see R5.03.52: a
        // sticking node exposes mu P rho_t_bar P^tau, P^tau = I - n_r (x)
        // n_r the tangent plane projector, which is positive semi-definite.
        // The tangent of a slipping node vanishes: the friction force is a
        // constant load during the internal solve. The rotation of the
        // tangent plane with the displacement is neglected, as in R5.03.52
        if (sticks) {
          for (int d1 = 0; d1 != this->mesh_dimension; ++d1) {
            for (int d2 = 0; d2 != this->mesh_dimension; ++d2) {
              const auto t =
                  (d1 == d2 ? real{1.0} : real{}) - n_r[d1] * n_r[d2];
              if (t != real{}) {
                jacobian.Add(dofs[d1], dofs[d2], bound * rho * t);
              }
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

  RigidBodyUnilateralContact::~RigidBodyUnilateralContact() = default;

}  // end of namespace mfem_mgis
