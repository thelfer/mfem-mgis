/*!
 * \file   src/UniformNormalDisplacementConstraint.cxx
 * \brief  This file implements the `UniformNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include <TFEL/Math/General/IEEE754.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/NormalConstraints.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief check that each boundary attribute matches at least one boundary
     * element of the mesh
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the constrained boundaries
     */
    template <bool parallel>
    void checkBoundaryAttributes(
        attributes::MayThrow, const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(boundary_attributes.size(), 0);
      for (std::size_t i = 0; i != boundary_attributes.size(); ++i) {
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
      for (std::size_t i = 0; i != boundary_attributes.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "UniformNormalDisplacementConstraint::"
              "UniformNormalDisplacementConstraint: boundary "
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
      checkParameters(
          may_throw, params,
          std::vector<std::string>{"Boundary", "Boundaries", "Strategy"});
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
    // building the normal constraint rows with buildNormalConstraints.
    // In parallel computations, the constraint matrix is processor-local: it
    // contains the rows associated with the nodes owned by the process, hence
    // the difference rows tie the local nodes to a local reference node. The
    // reference nodes of the different processes are then tied together by
    // the ConstrainedNewtonSolver nonlinear solver, see getCoarseRow.
    auto normal_row_starts = mfem::Array<int>{};
    std::unique_ptr<mfem::SparseMatrix> normal_constraints;
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      checkNormalDisplacementDimensions<true>(may_throw, fed);
      this->comm = fed.getFiniteElementSpace<true>().GetComm();
      checkBoundaryAttributes<true>(may_throw, fed, this->boundary_attributes);
      normal_constraints = buildNormalConstraints<true>(
          fed.getFiniteElementSpace<true>(), this->boundary_attributes,
          normal_row_starts);
#else  /* MFEM_USE_MPI */
      raise(
          "UniformNormalDisplacementConstraint::"
          "UniformNormalDisplacementConstraint: unsupported "
          "parallel computations");
#endif /* MFEM_USE_MPI */
    } else {
      checkNormalDisplacementDimensions<false>(may_throw, fed);
      checkBoundaryAttributes<false>(may_throw, fed, this->boundary_attributes);
      normal_constraints = buildNormalConstraints<false>(
          fed.getFiniteElementSpace<false>(), this->boundary_attributes,
          normal_row_starts);
    }
    const auto n_rows = normal_constraints->Height();
    // computing the norms of the normal constraint rows, i.e. the local
    // scaling factors h_i
    auto row_scales = std::vector<real>(n_rows);
    auto degenerate = false;
    for (int r = 0; r != n_rows; ++r) {
      auto norm = real{};
      for (int j = 0; j != normal_constraints->RowSize(r); ++j) {
        const auto v = normal_constraints->GetRowEntries(r)[j];
        norm += v * v;
      }
      if (tfel::math::ieee754::fpclassify(norm) == FP_ZERO) {
        degenerate = true;
      }
      row_scales[r] = std::sqrt(norm);
    }
    // the degenerate row may belong to one process only: every process shall
    // raise
    raise_if(!isTrueOnAllProcesses(fed, !degenerate),
             "UniformNormalDisplacementConstraint::"
             "UniformNormalDisplacementConstraint: degenerate boundary "
             "element");
    // NOTE: in parallel computations, a process may have no constrained node
    const auto n_nodes = std::max(normal_row_starts.Size() - 1, 0);
    // The reference node is the first one which has a single normal. A node
    // located on an edge may have several ones.
    auto reference = 0;
    auto single_block = true;
    for (int k = 0; k != n_nodes; ++k) {
      if (normal_row_starts[k + 1] == normal_row_starts[k] + 1) {
        reference = normal_row_starts[k];
        single_block = false;
        break;
      }
    }
    const auto add_row = [&normal_constraints, &row_scales](
                             std::map<int, real>& row, const int r,
                             const real factor) {
      for (int j = 0; j != normal_constraints->RowSize(r); ++j) {
        row[normal_constraints->GetRowColumns(r)[j]] +=
            factor * normal_constraints->GetRowEntries(r)[j] / row_scales[r];
      }
    };
    // building the difference rows n_i . u - n_ref . u = 0, where the rows
    // are divided by their norms so that the enforced quantity is the normal
    // displacement itself. The rows of a node form a block of constraints,
    // which shares the degrees of freedom of the reference node with the other
    // blocks. If all the nodes have several normals, the degrees of freedom of
    // the reference node are also constrained and a single block is used.
    this->constraint_matrix = std::make_unique<mfem::SparseMatrix>(
        n_rows > 0 ? n_rows - 1 : 0, normal_constraints->Width());
    this->row_starts.Append(0);
    auto row = 0;
    for (int k = 0; k != n_nodes; ++k) {
      for (int r = normal_row_starts[k]; r != normal_row_starts[k + 1]; ++r) {
        if (r == reference) {
          continue;
        }
        // the difference row spans the union of the columns of the two rows,
        // hence the entries are accumulated in a map
        std::map<int, real> difference;
        add_row(difference, r, 1);
        add_row(difference, reference, -1);
        for (const auto& [col, v] : difference) {
          if (tfel::math::ieee754::fpclassify(v) != FP_ZERO) {
            this->constraint_matrix->Add(row, col, v);
          }
        }
        ++row;
      }
      if ((!single_block) && (row != this->row_starts.Last())) {
        this->row_starts.Append(row);
      }
    }
    if (row != this->row_starts.Last()) {
      this->row_starts.Append(row);
    }
    this->constraint_matrix->Finalize();
    this->constraint_rhs.SetSize(this->constraint_matrix->Height());
    this->constraint_rhs = 0.0;
    // storing the normalized row of the reference node, used to recover the
    // common normal displacement
    this->reference_row = mfem::SparseMatrix(1, normal_constraints->Width());
    if (n_rows != 0) {
      std::map<int, real> entries;
      add_row(entries, reference, 1);
      for (const auto& [col, v] : entries) {
        if (tfel::math::ieee754::fpclassify(v) != FP_ZERO) {
          this->reference_row.Add(0, col, v);
        }
      }
    }
    this->reference_row.Finalize();
  }  // end of
     // UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint

  UniformNormalDisplacementConstraint::UniformNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed, const Parameters& params)
      : UniformNormalDisplacementConstraint(
            fed, getBoundaryIdentifiers(may_throw, fed, params)) {
    this->setStrategySpecifications(extractStrategySpecifications(may_throw, params));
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
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // mean value over the processes which have constrained nodes
      std::array<real, 2> sums = {
          value[0], this->reference_row.RowSize(0) == 0 ? real{0} : real{1}};
      MPI_Allreduce(MPI_IN_PLACE, sums.data(), 2,
                    mfem::MPITypeMap<real>::mpi_type, MPI_SUM, this->comm);
      // the count may vanish if no process has constrained nodes: the uniform
      // normal displacement is then undefined and zero is returned
      return sums[1] == real{} ? real{} : sums[0] / sums[1];
    }
#endif /* MFEM_USE_MPI */
    return value[0];
  }  // end of getUniformNormalDisplacement

  OptionalReference<const mfem::SparseMatrix>
  UniformNormalDisplacementConstraint::getCoarseRow() const noexcept {
    return &this->reference_row;
  }  // end of getCoarseRow

  UniformNormalDisplacementConstraint::~UniformNormalDisplacementConstraint() =
      default;

}  // end of namespace mfem_mgis
