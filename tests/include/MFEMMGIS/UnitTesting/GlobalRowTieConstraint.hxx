/*!
 * \file   tests/include/MFEMMGIS/UnitTesting/GlobalRowTieConstraint.hxx
 * \brief  This file declares a test constraint tying the horizontal
 * displacements of nodes of the mesh, exposed as global rows, see issue
 * #572. It is shared by the unit tests exercising the extra rows path of
 * the parallel coupled KKT system
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_GLOBALROWTIECONSTRAINT_HXX
#define LIB_MFEM_MGIS_GLOBALROWTIECONSTRAINT_HXX

#include <algorithm>
#include <memory>
#include <set>
#include <stdexcept>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MPI.hxx"

namespace mfem_mgis::unit_tests {

  /*!
   * \brief find the index of the mesh vertex located at the given coordinates
   * \param[in] mesh: mesh
   * \param[in] x: abscissa
   * \param[in] y: ordinate
   * \return the index of the vertex, -1 if no vertex is located at the given
   * coordinates
   */
  inline int findVertex(const mfem::Mesh& mesh,
                        const mfem_mgis::real x,
                        const mfem_mgis::real y) {
    for (int i = 0; i != mesh.GetNV(); ++i) {
      const auto& v = mesh.GetVertex(i);
      if ((std::abs(v[0] - x) < 1e-10) && (std::abs(v[1] - y) < 1e-10)) {
        return i;
      }
    }
    return -1;
  }  // end of findVertex

  /*!
   * \brief a multi-point constraint tying the horizontal displacements of
   * nodes of the mesh, exposed as global rows, see issue #572
   *
   * Each row reads `sum_k w_k u_x(node_k) = d_final t`, where the nodes are
   * identified by their coordinates, the `w_k` are the weights of the tied
   * degrees of freedom and `d_final` is the value of the right-hand side at
   * t = 1. The constraint has no local row: its rows are global rows, whose
   * columns are numbered in the global true degrees of freedom and whose
   * right-hand sides are provided by `getGlobalRowsRHS`.
   *
   * Each row is emitted on the process owning its first node, which is the
   * owner of the row, as required by `AbstractConstraint::getGlobalRows`. In
   * parallel computations, the processes owning the other nodes of a row
   * broadcast the global true dof number of these nodes, so that the row can
   * carry columns owned by other processes.
   */
  struct GlobalRowTieConstraint : mfem_mgis::ConstraintBase {
    //! \brief a node tied by a global row: coordinates and weight
    struct TiedNode {
      //! \brief abscissa of the node
      mfem_mgis::real x;
      //! \brief ordinate of the node
      mfem_mgis::real y;
      //! \brief weight of the horizontal displacement of the node
      mfem_mgis::real weight;
    };
    //! \brief a global row tying the horizontal displacements of nodes
    struct Row {
      //! \brief the tied nodes: the first node owns the row
      std::vector<TiedNode> nodes;
      //! \brief value of the right-hand side at t = 1
      mfem_mgis::real d_final;
    };
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] r: the global rows
     * \throws std::runtime_error if a tied node does not exist on the mesh
     */
    GlobalRowTieConstraint(const mfem_mgis::FiniteElementDiscretization& fed,
                           std::vector<Row> r)
        : rows(std::move(r)) {
#ifdef MFEM_USE_MPI
      if (fed.describesAParallelComputation()) {
        auto& mesh = fed.getMesh<true>();
        auto& fespace = fed.getFiniteElementSpace<true>();
        const auto comm = fespace.GetComm();
        auto rank = 0;
        MPI_Comm_rank(comm, &rank);
        // the global true dof numbering is the prefix sum of the local true
        // sizes in process order, as the enforcement machinery assumes it,
        // see issue #572
        const auto nranks = mfem_mgis::getMPISize(comm);
        auto local_sizes = std::vector<int>(nranks, 0);
        const auto ltdof = fespace.GetTrueVSize();
        MPI_Allgather(&ltdof, 1, MPI_INT, local_sizes.data(), 1, MPI_INT, comm);
        auto offsets = std::vector<long long>(nranks + 1, 0);
        for (auto p = 0; p != nranks; ++p) {
          offsets[p + 1] = offsets[p] + local_sizes[p];
        }
        const auto owner_of = [&offsets, nranks](const long long g) {
          for (auto p = 0; p != nranks; ++p) {
            if ((g >= offsets[p]) && (g < offsets[p + 1])) {
              return p;
            }
          }
          throw std::runtime_error(
              "GlobalRowTieConstraint: inconsistent global true dof "
              "numbering");
        };
        // the global true dof number of the tied nodes: a node is owned by
        // the process whose local mesh contains it, which broadcasts its
        // number. All the collective calls are performed even when a local
        // check fails, else the processes which fail would skip the
        // collectives of the other ones
        auto gvals = std::vector<std::vector<long long>>(this->rows.size());
        auto owns = std::vector<char>(this->rows.size(), 0);
        for (auto r = 0; r != static_cast<int>(this->rows.size()); ++r) {
          gvals[r].reserve(this->rows[r].nodes.size());
          for (const auto& node : this->rows[r].nodes) {
            auto g = static_cast<long long>(-1);
            const auto v = findVertex(mesh, node.x, node.y);
            if (v >= 0) {
              g = static_cast<long long>(
                  fespace.GetGlobalTDofNumber(fespace.DofToVDof(v, 0)));
            }
            auto all = g;
            MPI_Allreduce(&g, &all, 1, MPI_LONG_LONG, MPI_MAX, comm);
            if (all < 0) {
              throw std::runtime_error(
                  "GlobalRowTieConstraint: the tied nodes were not found on "
                  "the mesh");
            }
            gvals[r].push_back(all);
          }
          // the row is owned by the process owning its first node, i.e. by
          // the owner of its global true dof number. NOTE: the local mesh
          // can contain vertices owned by other processes, hence ownership
          // is determined by the global true dof numbering, not by the
          // local mesh
          owns[r] = (owner_of(gvals[r][0]) == rank) ? 1 : 0;
        }
        // emit the owned rows: their columns are numbered in the global true
        // dof numbering. A process owning no row exposes no global row
        auto n_owned = 0;
        for (auto r = 0; r != static_cast<int>(this->rows.size()); ++r) {
          if (owns[r] != 0) {
            ++n_owned;
          }
        }
        if (n_owned != 0) {
          // the columns are numbered in the global true dof numbering, hence
          // the matrix spans all the global true dofs, offsets[nranks], see
          // AbstractConstraint::getGlobalRows. NOTE: mfem::SparseMatrix checks
          // that the inserted columns are smaller than its width in debug
          // computations only, see issue #572
          this->global_rows = std::make_unique<mfem::SparseMatrix>(
              n_owned, static_cast<int>(offsets[nranks]));
        }
        this->global_rhs.SetSize(n_owned);
        this->owned_rows.reserve(n_owned);
        this->row_owner_counts.reserve(n_owned);
        for (auto r = 0; r != static_cast<int>(this->rows.size()); ++r) {
          if (owns[r] == 0) {
            continue;
          }
          const auto rl = static_cast<int>(this->owned_rows.size());
          this->owned_rows.push_back(r);
          auto owners = std::set<int>{};
          for (auto k = 0; k != static_cast<int>(gvals[r].size()); ++k) {
            this->global_rows->Add(rl, static_cast<int>(gvals[r][k]),
                                   this->rows[r].nodes[k].weight);
            owners.insert(owner_of(gvals[r][k]));
          }
          this->row_owner_counts.push_back(static_cast<int>(owners.size()));
        }
        if (this->global_rows != nullptr) {
          this->global_rows->Finalize();
        }
        return;
      }
#endif /* MFEM_USE_MPI */
      // in sequential computations, the global and the local numberings are
      // merged: all the rows are owned by the (single) process
      auto& mesh = fed.getMesh<false>();
      auto& fespace = fed.getFiniteElementSpace<false>();
      // the columns are numbered in the global true dof numbering, which is
      // merged with the local numbering: the matrix spans all the true dofs,
      // see AbstractConstraint::getGlobalRows. NOTE: mfem::SparseMatrix checks
      // that the inserted columns are smaller than its width in debug
      // computations only, see issue #572
      this->global_rows = std::make_unique<mfem::SparseMatrix>(
          static_cast<int>(this->rows.size()),
          static_cast<int>(fespace.GetTrueVSize()));
      this->global_rhs.SetSize(static_cast<int>(this->rows.size()));
      for (auto r = 0; r != static_cast<int>(this->rows.size()); ++r) {
        this->owned_rows.push_back(r);
        this->row_owner_counts.push_back(1);
        for (auto k = 0; k != static_cast<int>(this->rows[r].nodes.size());
             ++k) {
          const auto& node = this->rows[r].nodes[k];
          const auto v = findVertex(mesh, node.x, node.y);
          if (v < 0) {
            throw std::runtime_error(
                "GlobalRowTieConstraint: the tied nodes were not found on "
                "the mesh");
          }
          this->global_rows->Add(r, fespace.DofToVDof(v, 0), node.weight);
        }
      }
      this->global_rows->Finalize();
    }  // end of constructor
    //! \brief the global rows
    std::vector<Row> rows;
    //! \brief the indices of the rows owned by this process
    std::vector<int> owned_rows;
    //! \brief the owned global rows, null if this process owns no row
    std::unique_ptr<mfem::SparseMatrix> global_rows;
    //! \brief right-hand side of the owned global rows, empty if none is owned
    mfem::Vector global_rhs;
    //! \brief number of distinct processes owning the columns of each owned
    //! row
    std::vector<int> row_owner_counts;
    //! \brief the constraint matrix is empty: the rows are global rows
    mfem::SparseMatrix constraint_matrix;
    //! \brief no block structure: the constraint has no local row
    mfem::Array<int> row_starts;
    //! \brief the right-hand side of the local rows: empty
    mfem::Vector constraint_rhs;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override {
      return this->constraint_matrix;
    }  // end of getConstraintMatrix
    const mfem::Array<int>& getRowStarts() const noexcept override {
      return this->row_starts;
    }  // end of getRowStarts
    const mfem::Vector& getConstraintRHS() const noexcept override {
      return this->constraint_rhs;
    }  // end of getConstraintRHS
    /*!
     * \brief update the right-hand side of the owned global rows
     * \param[in] ctx: execution context, unused
     * \param[in] t: time at the end of the time step
     * \return true
     */
    [[nodiscard]] bool updateConstraintValue(
        mgis::Context& ctx, const mfem_mgis::real t) noexcept override {
      for (auto rl = 0; rl != static_cast<int>(this->owned_rows.size()); ++rl) {
        this->global_rhs[rl] = this->rows[this->owned_rows[rl]].d_final * t;
      }
      return true;
    }  // end of updateConstraintValue
    mfem_mgis::OptionalReference<const mfem::SparseMatrix> getGlobalRows()
        const noexcept override {
      return this->global_rows.get();
    }  // end of getGlobalRows
    const mfem::Vector& getGlobalRowsRHS() const noexcept override {
      return this->global_rhs;
    }  // end of getGlobalRowsRHS
    /*!
     * \brief get the largest number of distinct processes owning the columns
     * of the owned global rows
     * \return the largest number of distinct owners, zero if this process
     * owns no row: in sequential computations, the rows are local
     */
    [[nodiscard]] int maxOwners() const noexcept {
      auto m = 0;
      for (const auto c : this->row_owner_counts) {
        m = std::max(m, c);
      }
      return m;
    }  // end of maxOwners
    //! \brief destructor
    ~GlobalRowTieConstraint() override = default;
  };  // end of struct GlobalRowTieConstraint

}  // end of namespace mfem_mgis::unit_tests

#endif /* LIB_MFEM_MGIS_GLOBALROWTIECONSTRAINT_HXX */