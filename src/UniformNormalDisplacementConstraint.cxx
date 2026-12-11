/*!
 * \file   src/UniformNormalDisplacementConstraint.cxx
 * \brief  This file implements the `UniformNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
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
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformNormalDisplacementConstraint.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief check that each boundary attribute matches at least one boundary
     * element of the mesh
     * \param[in] fed: finite element discretization
     * \param[in] atts: identifiers of the constrained boundaries
     */
    template <bool parallel>
    void checkBoundaryAttributes(const FiniteElementDiscretization& fed,
                                 const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(atts.size(), 0);
      for (std::size_t i = 0; i != atts.size(); ++i) {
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
      for (std::size_t i = 0; i != atts.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "UniformNormalDisplacementConstraint::"
              "UniformNormalDisplacementConstraint: boundary "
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
            "UniformNormalDisplacementConstraint::"
            "UniformNormalDisplacementConstraint: the vector dimension "
            "of the finite element space (" +
            std::to_string(vdim) +
            ") must be equal to the spatial "
            "dimension of the mesh (" +
            std::to_string(dimension) + ")");
      }
    }  // end of checkNormalDisplacementDimensions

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
            "UniformNormalDisplacementConstraint: both Boundary and "
            "Boundaries parameters specified");
      }
      if (!contains(params, "Boundary") && !contains(params, "Boundaries")) {
        raise(
            "UniformNormalDisplacementConstraint: no parameter named "
            "Boundary nor Boundaries given");
      }
      const auto& p = contains(params, "Boundary")
                          ? get(may_throw, params, "Boundary")
                          : get(may_throw, params, "Boundaries");
      return getBoundariesIdentifiers(may_throw, fed, p);
    }  // end of getBoundaryIdentifiers

  }  // end of anonymous namespace

  UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        row_starts{},
        constraint_matrix{},
        constraint_rhs{} {
    if (this->boundary_attributes.empty()) {
      raise(
          "UniformNormalDisplacementConstraint::"
          "UniformNormalDisplacementConstraint: at least one "
          "boundary attribute is required");
    }
    // building the normal constraint rows with mfem::BuildNormalConstraints.
    // In parallel computations, the constraint matrix is processor-local: it
    // contains the rows associated with the nodes owned by the process, hence
    // the difference rows tie the local nodes to a local reference node. The
    // reference nodes of the different processes are then tied together by
    // the coarse stage of the ConstrainedNewtonSolver nonlinear solver, see
    // getCoarseRow.
    auto constrained_atts = mfem::Array<int>{};
    for (const auto att : this->boundary_attributes) {
      constrained_atts.Append(static_cast<int>(att));
    }
    auto normal_row_starts = mfem::Array<int>{};
    std::unique_ptr<mfem::SparseMatrix> normal_constraints;
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      checkNormalDisplacementDimensions<true>(fed);
      checkBoundaryAttributes<true>(fed, this->boundary_attributes);
      // NOTE: `mfem::ParBuildNormalConstraints` does not modify the finite
      // element space, it only reads the mesh and the dof numbering, hence
      // the const_cast
      auto& pfespace = const_cast<mfem::ParFiniteElementSpace&>(
          fed.getFiniteElementSpace<true>());
      normal_constraints =
          std::unique_ptr<mfem::SparseMatrix>{mfem::ParBuildNormalConstraints(
              pfespace, constrained_atts, normal_row_starts)};
#else  /* MFEM_USE_MPI */
      raise(
          "UniformNormalDisplacementConstraint::"
          "UniformNormalDisplacementConstraint: unsupported "
          "parallel computations");
#endif /* MFEM_USE_MPI */
    } else {
      checkNormalDisplacementDimensions<false>(fed);
      checkBoundaryAttributes<false>(fed, this->boundary_attributes);
      // NOTE: `mfem::BuildNormalConstraints` does not modify the finite
      // element space, it only reads the mesh and the dof numbering, hence
      // the const_cast
      auto& fespace = const_cast<mfem::FiniteElementSpace&>(
          fed.getFiniteElementSpace<false>());
      normal_constraints =
          std::unique_ptr<mfem::SparseMatrix>{mfem::BuildNormalConstraints(
              fespace, constrained_atts, normal_row_starts, false)};
    }
    const auto n_rows = normal_constraints->Height();
    // computing the norms of the normal constraint rows, i.e. the local
    // scaling factors h_i
    auto row_scales = std::vector<real>(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      auto norm = real{};
      for (int j = 0; j != normal_constraints->RowSize(r); ++j) {
        const auto v = normal_constraints->GetRowEntries(r)[j];
        norm += v * v;
      }
      if (norm == 0.0) {
        raise(
            "UniformNormalDisplacementConstraint::"
            "UniformNormalDisplacementConstraint: degenerate boundary "
            "element");
      }
      row_scales[r] = std::sqrt(norm);
    }
    // building the difference rows n_i . u - n_ref . u = 0, where the rows
    // are divided by their norms so that the enforced quantity is the normal
    // displacement itself. The first row is the reference row. All the
    // difference rows form a single block of constraints
    this->constraint_matrix = std::make_unique<mfem::SparseMatrix>(
        n_rows > 0 ? n_rows - 1 : 0, normal_constraints->Width());
    for (int r = 1; r != n_rows; ++r) {
      const auto* ref_columns = normal_constraints->GetRowColumns(0);
      const auto* ref_entries = normal_constraints->GetRowEntries(0);
      const auto n_ref = normal_constraints->RowSize(0);
      const auto* columns = normal_constraints->GetRowColumns(r);
      const auto* entries = normal_constraints->GetRowEntries(r);
      const auto n = normal_constraints->RowSize(r);
      // the difference row spans the union of the columns of the two rows,
      // hence the entries are accumulated in a map
      std::map<int, real> difference;
      for (int j = 0; j != n; ++j) {
        difference[columns[j]] += entries[j] / row_scales[r];
      }
      for (int k = 0; k != n_ref; ++k) {
        difference[ref_columns[k]] -= ref_entries[k] / row_scales[0];
      }
      for (const auto& [col, v] : difference) {
        if (v != 0.0) {
          this->constraint_matrix->Add(r - 1, col, v);
        }
      }
    }
    this->constraint_matrix->Finalize();
    this->row_starts.Append(0);
    this->row_starts.Append(this->constraint_matrix->Height());
    this->constraint_rhs.SetSize(this->constraint_matrix->Height());
    this->constraint_rhs = 0.0;
    // storing the normalized row of the reference node, used to recover the
    // common normal displacement
    this->reference_row = mfem::SparseMatrix(1, normal_constraints->Width());
    for (int j = 0; j != normal_constraints->RowSize(0); ++j) {
      const auto v = normal_constraints->GetRowEntries(0)[j] / row_scales[0];
      if (v != 0.0) {
        this->reference_row.Add(0, normal_constraints->GetRowColumns(0)[j], v);
      }
    }
    this->reference_row.Finalize();
  }  // end of
     // UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint

  UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : UniformNormalDisplacementConstraint(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategy(extractStrategy(may_throw, params));
  }  // end of
     // UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint

  const mfem::SparseMatrix&
  UniformNormalDisplacementConstraint::getConstraintMatrix() const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& UniformNormalDisplacementConstraint::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& UniformNormalDisplacementConstraint::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  real UniformNormalDisplacementConstraint::getUniformNormalDisplacement(
      const mfem::Vector& u) const noexcept {
    mfem::Vector value(1);
    this->reference_row.Mult(u, value);
    return value[0];
  }  // end of getUniformNormalDisplacement

  const mfem::SparseMatrix* UniformNormalDisplacementConstraint::getCoarseRow()
      const noexcept {
    return &this->reference_row;
  }  // end of getCoarseRow

  UniformNormalDisplacementConstraint::~UniformNormalDisplacementConstraint() =
      default;

}  // end of namespace mfem_mgis