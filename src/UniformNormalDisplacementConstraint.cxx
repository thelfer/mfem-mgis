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
    void checkBoundaryAttributes(const FiniteElementDiscretization& fed,
                                 const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<false>();
      for (const auto att : atts) {
        auto found = false;
        for (int b = 0; b != mesh.GetNBE(); ++b) {
          if (mesh.GetBdrAttribute(b) == static_cast<int>(att)) {
            found = true;
            break;
          }
        }
        if (!found) {
          raise(
              "UniformNormalDisplacementConstraint::"
              "UniformNormalDisplacementConstraint: boundary "
              "attribute " +
              std::to_string(att) + " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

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
    if (fed.describesAParallelComputation()) {
      raise(
          "UniformNormalDisplacementConstraint::"
          "UniformNormalDisplacementConstraint: parallel computations are "
          "not supported for the moment, since the single block of "
          "constraints spans all the constrained nodes of the boundaries");
    }
    checkBoundaryAttributes(fed, this->boundary_attributes);
    // building the normal constraint rows with mfem::BuildNormalConstraints
    auto constrained_atts = mfem::Array<int>{};
    for (const auto att : this->boundary_attributes) {
      constrained_atts.Append(static_cast<int>(att));
    }
    auto normal_row_starts = mfem::Array<int>{};
    // NOTE: `mfem::BuildNormalConstraints` does not modify the finite
    // element space, it only reads the mesh and the dof numbering, hence
    // the const_cast
    auto& fespace = const_cast<mfem::FiniteElementSpace&>(
        fed.getFiniteElementSpace<false>());
    auto normal_constraints =
        std::unique_ptr<mfem::SparseMatrix>{mfem::BuildNormalConstraints(
            fespace, constrained_atts, normal_row_starts, false)};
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

  UniformNormalDisplacementConstraint::~UniformNormalDisplacementConstraint() =
      default;

}  // end of namespace mfem_mgis