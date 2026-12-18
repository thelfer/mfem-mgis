/*!
 * \file   src/RigidBodyUnilateralContact.cxx
 * \brief  This file implements the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <cmath>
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
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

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

    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraintsDispatch(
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
        checkNormalDisplacementDimensions<true>(fed);
        checkBoundaryAttributes<true>(fed, atts);
        return buildNormalConstraints<true>(fed.getFiniteElementSpace<true>(),
                                            atts, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkNormalDisplacementDimensions<false>(fed);
      checkBoundaryAttributes<false>(fed, atts);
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
    // the rows built by buildNormalConstraints provide the scale factor
    // and the outward normal of each node
    auto blocks = mfem::Array<int>{};
    const auto boundary_normals =
        buildNormalConstraintsDispatch(fed, this->boundary_attributes, blocks);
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
    checkTrueOutwardBoundariesDispatch(fed, this->boundary_attributes);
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
          n_b[p - dofs.begin()] += boundary_normals->GetRowEntries(r)[j];
        }
      }
      const auto scale = static_cast<real>(n_b.Norml2());
      if (scale == 0.0) {
        raise(
            "RigidBodyUnilateralContact::"
            "RigidBodyUnilateralContact: degenerate boundary "
            "element");
      }
      n_b /= scale;
      this->row_scales.push_back(scale);
      this->row_boundary_normals.push_back(n_b);
    }
    // the candidate matrix is empty until the rigid body outer surface is
    // defined with `defineRigidBodyOuterSurface`
    this->candidate_matrix =
        std::make_unique<mfem::SparseMatrix>(0, this->true_vsize);
    this->row_starts.Append(0);
  }  // end of
     // RigidBodyUnilateralContact::RigidBodyUnilateralContact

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
      for (const auto& [name, value] : model_parameters) {
        if (name == "Method") {
          if (!is<std::string>(value)) {
            raise("the Method parameter of the friction model '" + model +
                  "' must be a string");
          }
          method = get<std::string>(may_throw, model_parameters, "Method");
          if (method != "FrictionForce" && method != "FixedMultiplier" &&
              method != "Regularized") {
            raise("invalid friction method '" + method +
                  "': expected "
                  "'FrictionForce', 'FixedMultiplier' or 'Regularized'");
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
        } else {
          raise("unknown parameter '" + name + "' of the friction model '" +
                model +
                "': expected 'Method', 'FrictionCoefficient' and/or "
                "'Regularization'");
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
      this->friction_model = model;
      this->friction_method = method;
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
    this->row_tangents.resize(n_rows);
    this->sticking_rows.assign(n_rows, 1);
    this->row_reference_displacements.resize(n_rows);
    this->row_friction_forces.resize(n_rows);
    this->row_slip_directions.resize(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      for (auto* const v :
           {&(this->row_reference_displacements[r]),
            &(this->row_friction_forces[r]), &(this->row_slip_directions[r])}) {
        v->SetSize(this->mesh_dimension);
        *v = 0.0;
      }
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
      // the nodes which interpenetrate are added to the active set. The
      // tolerance is relative to the largest displacement
      auto umax = u.Size() != 0 ? static_cast<real>(u.Normlinf()) : real{};
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        MPI_Allreduce(MPI_IN_PLACE, &umax, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_MAX, this->comm);
      }
#endif /* MFEM_USE_MPI */
      auto changed = false;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        const auto penetration =
            (this->gap_work[r] - this->row_gaps[r]) / this->row_scales[r];
        if ((!this->active_rows[r]) && (penetration > gap_tolerance * umax)) {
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

  bool RigidBodyUnilateralContact::releaseTensileRows(
      Context& ctx, const mfem::Vector& row_multipliers,
      const real tolerance) noexcept {
    try {
      if (!this->surface_function) {
        // the constraint data has not been built yet: nothing to release
        return false;
      }
      // contact cannot pull: a node whose normal multiplier is tensile must
      // lift off
      auto released = false;
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto nr = this->exposed_normal_rows[r];
        if (nr < 0 || nr >= row_multipliers.Size()) {
          continue;
        }
        if (row_multipliers[nr] * this->row_scales[r] < -tolerance) {
          // the node lifts off: it leaves the active set and does not carry
          // any friction force. If it comes back to contact during this time
          // step, it slips: locking it would pull on it again
          this->active_rows[r] = 0;
          this->sticking_rows[r] = 0;
          this->row_friction_forces[r] = 0.0;
          this->row_slip_directions[r] = 0.0;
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

  bool RigidBodyUnilateralContact::exposesTangentialRows(int r) const noexcept {
    if (!this->hasFriction()) {
      return false;
    }
    if (this->friction_method == "FrictionForce") {
      return this->sticking_rows[r] != 0;
    }
    if (this->friction_method != "FixedMultiplier") {
      // the Regularized method differentiates the friction law directly and
      // exposes no tangential row
      return false;
    }
    // FixedMultiplier: the tangential rows are exposed for every active node:
    // the multiplier of the slipping nodes is prescribed
    return this->active_rows[r] != 0;
  }  // end of exposesTangentialRows

  void RigidBodyUnilateralContact::rebuildExposedData() noexcept {
    const auto width = this->candidate_matrix->Width();
    auto n_active = 0;
    for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      ++n_active;
      if (this->exposesTangentialRows(r)) {
        // a sticking node exposes the tangential rows locking its tangential
        // displacement, in addition to its normal row
        n_active += this->row_tangents[r].size();
      }
    }
    this->constraint_matrix =
        std::make_unique<mfem::SparseMatrix>(n_active, width);
    this->constraint_rhs.SetSize(n_active);
    this->exposed_candidate_rows.resize(n_active);
    this->exposed_normal_rows.assign(this->active_rows.size(), -1);
    this->row_starts.DeleteAll();
    this->row_starts.Append(0);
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
      this->exposed_candidate_rows[new_row] = r;
      this->exposed_normal_rows[r] = new_row;
      ++new_row;
      if (this->exposesTangentialRows(r)) {
        for (const auto& t : this->row_tangents[r]) {
          for (int d = 0; d != this->mesh_dimension; ++d) {
            const auto v = this->row_scales[r] * t[d];
            if (v != 0.0) {
              this->constraint_matrix->Add(new_row, this->row_dofs[r][d], v);
            }
          }
          this->exposed_candidate_rows[new_row] = r;
          ++new_row;
        }
      }
      // each node defines a block of the exposed constraint matrix
      this->row_starts.Append(new_row);
    }
    this->constraint_matrix->Finalize();
    this->fillExposedRHS();
  }  // end of rebuildExposedData

  void RigidBodyUnilateralContact::fillExposedRHS() noexcept {
    auto j = 0;
    for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
      if (!this->active_rows[r]) {
        continue;
      }
      this->constraint_rhs[j++] = this->row_gaps[r];
      if (this->exposesTangentialRows(r)) {
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          // a sticking node keeps its tangential displacement at the
          // beginning of the time step
          this->constraint_rhs[j++] =
              this->row_scales[r] *
              (this->row_tangents[r][k] * this->row_reference_displacements[r]);
        }
      }
    }
  }  // end of fillExposedRHS

  bool RigidBodyUnilateralContact::addFrictionContribution(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& normal_multipliers,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian) noexcept {
    try {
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
        // the normal force supported by the node, which is null if the node
        // is in traction
        const auto lambda_N = std::max(normal_multipliers[j], real{});
        const auto& n_r = this->row_contact_normals[r];
        const auto s = this->computeSlip(r, u);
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

  mfem::Vector RigidBodyUnilateralContact::computeSlip(
      int r, const mfem::Vector& u) const {
    auto s = mfem::Vector(this->mesh_dimension);
    for (int d = 0; d != this->mesh_dimension; ++d) {
      s[d] = u[this->row_dofs[r][d]] - this->row_reference_displacements[r][d];
    }
    const auto& n = this->row_contact_normals[r];
    s.Add(-(s * n), n);
    return s;
  }  // end of computeSlip

  bool RigidBodyUnilateralContact::initializeFrictionState(
      Context& ctx,
      const mfem::Vector& u0,
      const std::set<size_type>& handled_dofs) noexcept {
    try {
      this->slip_stiffness = 0;
      this->row_slips.resize(this->active_rows.size());
      this->row_tangential_forces.resize(this->active_rows.size());
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        const auto& dofs = this->row_dofs[r];
        for (int d = 0; d != this->mesh_dimension; ++d) {
          this->row_reference_displacements[r][d] = u0[dofs[d]];
        }
        this->sticking_rows[r] = 1;
        this->row_friction_forces[r] = 0.0;
        this->row_slips[r].SetSize(0);
        // the node cannot be locked along the tangents which involve a degree
        // of freedom already handled
        this->buildRowTangent(r);
        std::erase_if(this->row_tangents[r], [&](const mfem::Vector& t) {
          for (int d = 0; d != this->mesh_dimension; ++d) {
            if ((t[d] != 0.0) && handled_dofs.contains(dofs[d])) {
              return true;
            }
          }
          return false;
        });
      }
      this->rebuildExposedData();
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of initializeFrictionState

  bool RigidBodyUnilateralContact::updateFrictionState(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& forces,
      const real force_tolerance,
      const real slip_tolerance,
      bool& changed) noexcept {
    try {
      changed = false;
      if (this->friction_method != "FrictionForce" &&
          this->friction_method != "FixedMultiplier") {
        // the Regularized method differentiates the friction law directly
        // and has no friction state to update
        return true;
      }
      // tangential forces and slips given by the last resolution. The secant
      // stiffness between them is estimated from the last two resolutions
      real products[2] = {0, 0};
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        auto& slip = this->row_slips[r];
        auto& force = this->row_tangential_forces[r];
        const auto previous_slip = slip;
        const auto previous_force = force;
        slip.SetSize(0);
        if (!this->active_rows[r]) {
          continue;
        }
        slip = this->computeSlip(r, u);
        force = this->row_friction_forces[r];
        if (this->sticking_rows[r]) {
          // tangential reaction, which prevents the slip
          force = 0.0;
          for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
            force.Add(forces[this->exposed_normal_rows[r] + 1 + k],
                      this->row_tangents[r][k]);
          }
        }
        if (previous_slip.Size() != 0) {
          for (int d = 0; d != this->mesh_dimension; ++d) {
            const auto ds = slip[d] - previous_slip[d];
            products[0] -= ds * (force[d] - previous_force[d]);
            products[1] += ds * ds;
          }
        }
      }
#ifdef MFEM_USE_MPI
      if (this->comm != MPI_COMM_NULL) {
        MPI_Allreduce(MPI_IN_PLACE, products, 2,
                      mfem::MPITypeMap<real>::mpi_type, MPI_SUM, this->comm);
      }
#endif /* MFEM_USE_MPI */
      if (products[0] > 0) {
        this->slip_stiffness = products[0] / products[1];
      }
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        const auto bound =
            this->friction_coefficient *
            std::max(forces[this->exposed_normal_rows[r]], real{});
        const auto& slip = this->row_slips[r];
        const auto& force = this->row_tangential_forces[r];
        const auto slip_norm = slip.Norml2();
        const auto force_norm = force.Norml2();
        auto& direction = this->row_slip_directions[r];
        if (this->sticking_rows[r]) {
          if (slip_norm > slip_tolerance) {
            // the slip is imposed by another constraint
            direction.Set(1 / slip_norm, slip);
          } else if (force_norm > bound + force_tolerance) {
            // without this reaction, the node would slip along it
            direction.Set(1 / force_norm, force);
          } else {
            continue;
          }
          this->sticking_rows[r] = 0;
          changed = true;
        } else if (slip_norm > slip_tolerance) {
          // the friction force is corrected by the slip and projected on the
          // Coulomb cone. The direction of the slip can't be used directly,
          // as it also depends on the friction force
          auto trial = slip;
          if (this->slip_stiffness > 0) {
            trial *= this->slip_stiffness;
            trial.Add(bound, direction);
          }
          const auto trial_norm = trial.Norml2();
          if ((slip * direction < -slip_tolerance) && (trial_norm < bound)) {
            // the friction force does not oppose the slip: the node sticks
            this->sticking_rows[r] = 1;
            this->row_friction_forces[r] = 0.0;
            changed = true;
            continue;
          }
          if (trial_norm > 0) {
            direction.Set(1 / trial_norm, trial);
          }
        }
        this->row_friction_forces[r].Set(bound, direction);
      }
      if (changed) {
        this->rebuildExposedData();
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateFrictionState

  bool RigidBodyUnilateralContact::getPrescribedMultipliers(
      Context& ctx, mfem::Array<int>& rows, mfem::Vector& targets) noexcept {
    try {
      rows.DeleteAll();
      targets.SetSize(0);
      if (this->friction_method != "FixedMultiplier") {
        return true;
      }
      auto values = std::vector<real>{};
      for (std::size_t r = 0; r != this->active_rows.size(); ++r) {
        // only the slipping nodes have a prescribed multiplier: the sticking
        // nodes keep their tangential rows as equalities
        if (!this->exposesTangentialRows(r) || this->sticking_rows[r]) {
          continue;
        }
        const int nr = this->exposed_normal_rows[r];
        if (nr < 0) {
          continue;
        }
        for (std::size_t k = 0; k != this->row_tangents[r].size(); ++k) {
          rows.Append(nr + static_cast<int>(k) + 1);
          values.push_back(this->row_tangents[r][k] *
                           this->row_friction_forces[r]);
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

  RigidBodyUnilateralContact::~RigidBodyUnilateralContact() = default;

}  // end of namespace mfem_mgis