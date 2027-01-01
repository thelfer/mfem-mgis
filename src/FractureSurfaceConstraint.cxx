/*!
 * \file   src/FractureSurfaceConstraint.cxx
 * \brief  This file implements the `FractureSurfaceConstraint` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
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
#include <TFEL/Math/General/IEEE754.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief tolerance used to decide whether a node interpenetrates, relative
     * to the largest displacement
     */
    constexpr const auto gap_tolerance = real{1e-10};

    template <bool parallel>
    void checkBoundaryAttributes(
        attributes::MayThrow, const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(boundary_attributes.size(), 0);
      for (size_type i = 0; i != boundary_attributes.size(); ++i) {
        for (int b = 0; b != mesh.GetNBE(); ++b) {
          if (mesh.GetBdrAttribute(b) ==
              static_cast<int>(boundary_attributes[i])) {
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
        auto global_found = std::vector<int>(boundary_attributes.size(), 0);
        MPI_Allreduce(local_found.data(), global_found.data(),
                      local_found.size(), MPI_INT, MPI_MAX, comm);
        local_found = std::move(global_found);
      }
#endif /* MFEM_USE_MPI */
      for (size_type i = 0; i != boundary_attributes.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "FractureSurfaceConstraint::"
              "FractureSurfaceConstraint: boundary "
              "attribute " +
              std::to_string(boundary_attributes[i]) +
              " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

    /*!
     * \brief check that the vector dimension of the finite element space is
     * equal to the spatial dimension of the mesh
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] fed: finite element discretization
     * \throws std::runtime_error if the vector dimension differs from the
     * spatial dimension of the mesh
     * \note the normal displacement constraints rely on
     * buildNormalConstraints, which computes the normals with
     * mfem::CalcOrtho; the latter requires the number of components of the
     * unknowns, i.e. the vector dimension of the finite element space, to be
     * equal to the spatial dimension of the mesh
     */
    template <bool parallel>
    void checkNormalDisplacementDimensions(
        attributes::MayThrow, const FiniteElementDiscretization& fed) {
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
        attributes::MayThrow may_throw,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes,
        mfem::Array<int>& row_starts) {
      if (boundary_attributes.empty()) {
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: at least one "
            "boundary attribute is required");
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkNormalDisplacementDimensions<true>(may_throw, fed);
        checkBoundaryAttributes<true>(may_throw, fed, boundary_attributes);
        return buildNormalConstraints<true>(fed.getFiniteElementSpace<true>(),
                                            boundary_attributes, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "FractureSurfaceConstraint::"
            "FractureSurfaceConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkNormalDisplacementDimensions<false>(may_throw, fed);
      checkBoundaryAttributes<false>(may_throw, fed, boundary_attributes);
      return buildNormalConstraints<false>(fed.getFiniteElementSpace<false>(),
                                           boundary_attributes, row_starts);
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
      checkParameters(
          may_throw, params,
          std::vector<std::string>{"Boundary", "Boundaries", "Strategy"});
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
     *   `buildNormalConstraints` at the parametric center of the element,
     *   points away from the interior of the associated volume element. The
     *   interior of the volume element is approximated by the average of its
     *   corner vertices, which is valid for convex elements.
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the constrained boundaries
     * \return an empty string if the check passes, else the error message
     */
    template <bool parallel>
    std::string checkTrueOutwardBoundaries(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      auto& mesh = fed.getMesh<parallel>();
      const auto dim = mesh.Dimension();

      // constrained boundary elements
      std::vector<int> constrained_bdr;
      for (int i = 0; i != mesh.GetNBE(); ++i) {
        const int att = mesh.GetBdrAttribute(i);
        if (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                      att) != boundary_attributes.end()) {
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
        attributes::MayThrow,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        auto msg = checkTrueOutwardBoundaries<true>(fed, boundary_attributes);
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
      auto msg = checkTrueOutwardBoundaries<false>(fed, boundary_attributes);
      if (!msg.empty()) {
        raise(msg);
      }
    }  // end of checkTrueOutwardBoundariesDispatch

    /*!
     * \brief collect the coordinates of the boundary node associated with
     * each candidate row
     * \param[in] fed: finite element discretization
     * \param[in] rows: candidate rows
     * \return the coordinates of the boundary node associated with each
     * candidate row
     */
    template <bool parallel>
    std::vector<mfem::Vector> collectRowCoordinates(
        const FiniteElementDiscretization& fed,
        const mfem::SparseMatrix& rows) {
      // the finite element space is not modified, hence the const_cast
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          fed.getFiniteElementSpace<parallel>());
      const auto dim = fed.getMesh<parallel>().Dimension();
      auto coordinates =
          std::vector<mfem::Vector>(rows.Height(), mfem::Vector(dim));
      for (int d = 0; d != dim; ++d) {
        // all the degrees of freedom of a node are equal to its coordinate `d`
        auto coordinate = mfem::VectorFunctionCoefficient(
            fespace.GetVDim(),
            [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
        auto f = GridFunction<parallel>(&fespace);
        f.ProjectCoefficient(coordinate);
        auto values = mfem::Vector{};
        f.GetTrueDofs(values);
        for (int r = 0; r != rows.Height(); ++r) {
          coordinates[r][d] = values[rows.GetRowColumns(r)[0]];
        }
      }
      return coordinates;
    }  // end of collectRowCoordinates

    std::vector<mfem::Vector> collectRowCoordinatesDispatch(
        const FiniteElementDiscretization& fed,
        const mfem::SparseMatrix& rows) {
#ifdef MFEM_USE_MPI
      if (fed.describesAParallelComputation()) {
        return collectRowCoordinates<true>(fed, rows);
      }
#endif /* MFEM_USE_MPI */
      return collectRowCoordinates<false>(fed, rows);
    }  // end of collectRowCoordinatesDispatch

  }  // end of anonymous namespace

  FractureSurfaceConstraint::FractureSurfaceConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        candidate_row_starts{},
        candidate_matrix(buildNormalConstraintsDispatch(
            may_throw, fed, this->boundary_attributes,
            this->candidate_row_starts)),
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
    auto degenerate = false;
    for (int r = 0; r != n_rows; ++r) {
      auto norm = real{};
      for (int j = 0; j != this->candidate_matrix->RowSize(r); ++j) {
        const auto v = this->candidate_matrix->GetRowEntries(r)[j];
        norm += v * v;
      }
      if (tfel::math::ieee754::fpclassify(norm) == FP_ZERO) {
        degenerate = true;
      }
      this->row_scales[r] = std::sqrt(norm);
    }
    // the degenerate row may belong to one process only, whereas the next
    // steps are collective: every process shall raise
    raise_if(!isTrueOnAllProcesses(fed, !degenerate),
             "FractureSurfaceConstraint::"
             "FractureSurfaceConstraint: degenerate boundary "
             "element");
    // the direction of the inequality presumes that the normals are oriented
    // outward, which presupposes that the constrained boundary is a true
    // boundary, i.e. that each constrained boundary element belongs to a
    // unique volume element
    checkTrueOutwardBoundariesDispatch(may_throw, fed,
                                       this->boundary_attributes);
    // coordinates of the boundary node associated with each candidate row,
    // used to evaluate the admissible maximal normal displacement
    this->mesh_dimension = getSpaceDimension(fed);
    this->row_coordinates =
        collectRowCoordinatesDispatch(fed, *(this->candidate_matrix));
#ifdef MFEM_USE_MPI
    if (fed.describesAParallelComputation()) {
      this->comm = fed.getFiniteElementSpace<true>().GetComm();
    }
#endif /* MFEM_USE_MPI */
    // the admissible maximal normal displacement is zero until it is set with
    // the `addGap` method
    this->row_gaps.assign(n_rows, 0.0);
    // the active set is initially empty: the constraint is activated by the
    // active-set method implemented in `ConstrainedNewtonSolver`, starting
    // from an unconstrained trial solve
    this->active_rows.assign(n_rows, 0);
    this->saved_active_rows = this->active_rows;
    this->rebuildExposedData();
  }  // end of
     // FractureSurfaceConstraint::FractureSurfaceConstraint

  FractureSurfaceConstraint::FractureSurfaceConstraint(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : FractureSurfaceConstraint(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategySpecifications(extractStrategySpecifications(may_throw, params));
  }  // end of
     // FractureSurfaceConstraint::FractureSurfaceConstraint

  void FractureSurfaceConstraint::rebuildExposedData() {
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

  void FractureSurfaceConstraint::revert() {
    // the active set and the row gaps computed during the discarded resolution
    // are dropped: updateActiveSet is monotone and would otherwise carry the
    // rows activated by an overshoot into the retry. The active set of the
    // beginning of the time step is restored, as the structure may not be in
    // equilibrium without the contact. The row gaps are recomputed by
    // updateConstraintValue during the next resolution, see the H3 audit
    // finding
    this->active_rows = this->saved_active_rows;
    for (auto& g : this->row_gaps) {
      g = 0.0;
    }
    this->rebuildExposedData();
  }  // end of revert

  void FractureSurfaceConstraint::update() {
    this->saved_active_rows = this->active_rows;
  }  // end of update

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
    // the gaps are computed in a local vector and committed on success, so
    // that a failure leaves the previous gaps intact. A gap which is not a
    // number is rejected: the comparisons of `updateActiveSet` would be false
    // and the node would silently be free to interpenetrate
    auto new_row_gaps = std::vector<real>(this->row_gaps.size());
    for (std::size_t r = 0; r != new_row_gaps.size(); ++r) {
      new_row_gaps[r] =
          this->row_scales[r] * this->gap_function(this->row_coordinates[r], t);
      raise_if(std::isnan(new_row_gaps[r]),
               "FractureSurfaceConstraint::computeRowGaps: the admissible "
               "maximal normal displacement is not a number at one of the "
               "boundary nodes");
    }
    this->row_gaps = std::move(new_row_gaps);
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

  bool FractureSurfaceConstraint::addGap(
      Context& ctx, std::function<real(real, real, real)> gap) noexcept {
    if (this->mesh_dimension != 2) {
      std::ignore = ctx.registerErrorMessage(
          "FractureSurfaceConstraint::addGap: the gap function taking three "
          "arguments (x, y, t) is meant for two dimensional meshes, whereas "
          "the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    // an empty gap function would only fail at evaluation time and would
    // poison the constraint: every evaluation would throw, see the A35 audit
    // finding
    if (!gap) {
      return ctx.registerErrorMessage(
          "FractureSurfaceConstraint::addGap: the gap function must not be "
          "empty");
    }
    // the previous gap function is kept so that a failure leaves the
    // constraint unchanged: the assignment below is rolled back if the gaps
    // cannot be computed, see the A35 audit finding
    auto previous_gap_function = this->gap_function;
    this->gap_function = [gap = std::move(gap)](const mfem::Vector& x,
                                                const real t) {
      return gap(x[0], x[1], t);
    };
    try {
      this->computeRowGaps(0.0);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      this->gap_function = std::move(previous_gap_function);
      return false;
    }
    this->fillExposedRHS();
    return true;
  }  // end of addGap

  bool FractureSurfaceConstraint::addGap(
      Context& ctx, std::function<real(real, real, real, real)> gap) noexcept {
    if (this->mesh_dimension != 3) {
      std::ignore = ctx.registerErrorMessage(
          "FractureSurfaceConstraint::addGap: the gap function taking four "
          "arguments (x, y, z, t) is meant for three dimensional meshes, "
          "whereas the spatial dimension of the mesh is " +
          std::to_string(this->mesh_dimension));
      return false;
    }
    // an empty gap function would only fail at evaluation time and would
    // poison the constraint: every evaluation would throw, see the A35 audit
    // finding
    if (!gap) {
      return ctx.registerErrorMessage(
          "FractureSurfaceConstraint::addGap: the gap function must not be "
          "empty");
    }
    // the previous gap function is kept so that a failure leaves the
    // constraint unchanged: the assignment below is rolled back if the gaps
    // cannot be computed, see the A35 audit finding
    auto previous_gap_function = this->gap_function;
    this->gap_function = [gap = std::move(gap)](const mfem::Vector& x,
                                                const real t) {
      return gap(x[0], x[1], x[2], t);
    };
    try {
      this->computeRowGaps(0.0);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      this->gap_function = std::move(previous_gap_function);
      return false;
    }
    this->fillExposedRHS();
    return true;
  }  // end of addGap

  std::optional<bool> FractureSurfaceConstraint::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    try {
      // computing the gaps `h_i n_i . u` for all the candidate rows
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
      return std::nullopt;
    }
  }  // end of updateActiveSet

  std::optional<bool> FractureSurfaceConstraint::releaseTensileRows(
      Context& ctx,
      const mfem::Vector& row_multipliers,
      const real tolerance) noexcept {
    try {
      auto changed = false;
      auto j = 0;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        if (!this->active_rows[r]) {
          continue;
        }
        if (row_multipliers[j] * this->row_scales[r] < -tolerance) {
          this->active_rows[r] = 0;
          changed = true;
        }
        ++j;
      }
      if (changed) {
        this->rebuildExposedData();
      }
      return changed;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return std::nullopt;
    }
  }  // end of FractureSurfaceConstraint::releaseTensileRows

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

  OptionalReference<const mfem::SparseMatrix>
  FractureSurfaceConstraint::getCandidateConstraintMatrix() const noexcept {
    return this->candidate_matrix.get();
  }  // end of getCandidateConstraintMatrix

  FractureSurfaceConstraint::~FractureSurfaceConstraint() = default;

}  // end of namespace mfem_mgis
