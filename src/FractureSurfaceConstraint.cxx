/*!
 * \file   src/FractureSurfaceConstraint.cxx
 * \brief  This file implements the `FractureSurfaceConstraint` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <cmath>
#include <map>
#include <string>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/linalg/constraints.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Config.hxx"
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
                      std::vector<std::string>{"Boundary", "Boundaries"});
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

  }  // end of anonymous namespace

  FractureSurfaceConstraint::FractureSurfaceConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        candidate_row_starts{},
        candidate_matrix(buildNormalConstraintsDispatch(
            fed, this->boundary_attributes, this->candidate_row_starts)),
        row_scales{},
        active_rows{},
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
    this->constraint_rhs = 0.0;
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
  }  // end of rebuildExposedData

  bool FractureSurfaceConstraint::updateActiveSet(
      Context& ctx, const mfem::Vector& u) noexcept {
    try {
      // computing the gaps `h_i n_i . u` for all the candidate rows
      this->gap_work.SetSize(this->candidate_matrix->Height());
      this->candidate_matrix->Mult(u, this->gap_work);
      // a node is added to the active set as soon as its gap `n_i . u_i` is
      // greater than or equal to `-gap_tolerance`, i.e. as soon as it is at
      // contact or interpenetrating. Nodes already in the active set are kept
      // (the active set grows monotonically), which prevents chattering
      auto changed = false;
      for (int r = 0; r != this->candidate_matrix->Height(); ++r) {
        if (this->active_rows[r]) {
          continue;
        }
        const auto gap = this->gap_work[r] / this->row_scales[r];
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