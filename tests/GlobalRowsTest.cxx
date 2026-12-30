/*!
 * \file   tests/GlobalRowsTest.cxx
 * \brief  Test of the global rows of the constraints enforced by Lagrange
 * multipliers, see issue #572. A global row is a constraint row whose
 * columns are numbered in the global true degrees of freedom and whose
 * columns span several processes: the enforcement splits it into its local
 * part, appended to the multiplier matrix, and its remote part, carried by
 * the parallel multiplier matrix as an off-diagonal entry of the coupled KKT
 * system. The test constraint ties the horizontal displacement of two nodes
 * of the mesh, `u_x(A) - u_x(B) = d(t)`, through a single global row emitted
 * on the process owning the node A. Two load cases are considered, on a unit
 * square in the hypothesis of plane strain, with lambda = mu = 1:
 *
 * - a compressive pressure p(t) is imposed on the top boundary
 *   (attribute 4), the normal displacement is constrained on the bottom and
 *   on the left boundaries through constraints enforced by elimination and
 *   the normal displacement is uniform on the top boundary through a
 *   constraint enforced by elimination, which is the eliminated coarse-row
 *   constraint of the mixed-strategy problem, and the tied displacement is
 *   imposed through the global row enforced by Lagrange multipliers. The
 *   right-hand side of the global row is the value taken by the tied
 *   quantity by the analytical solution of the associated linear elasticity
 *   problem,
 *
 *   ```
 *   u(x, y) = ( p(t) x / 8, -3 p(t) y / 8 )
 *   ```
 *
 *   hence the constraint is satisfied passively and the solution is compared
 *   with the analytical one. The prediction is exact for this linear problem:
 *   the Newton iterations converge at the first iteration.
 *
 * - the same problem without the uniform normal displacement constraint, and
 *   the tied displacement imposed through a right-hand side different from
 *   the value taken by the unconstrained solution: the constraint changes
 *   the solution. Its enforcement is checked directly: the tied quantity is
 *   recovered from the solution, gathered in the global true dof numbering,
 *   and compared with the imposed value.
 *
 * In both cases the global row spans two processes, which is checked, and
 * the Lagrange multipliers are finite.
 *
 * Three further cases check the generalisation of the global rows, see
 * issue #572:
 *
 * - a constraint exposing several global rows, each tying a pair of nodes:
 *   in parallel computations the pairs lie on distinct processes and each
 *   row is owned by the process owning its first node;
 * - a constraint exposing a single global row whose columns span three
 *   processes: this is the configuration which exposed the bug in the
 *   interleaved numbering of the remote multiplier rows, fixed by commit
 *   48ee1866a1. The case is skipped when the computation does not run on
 *   at least three processes;
 * - a problem mixing the tie rows synthesised from the coarse couplings of
 *   the uniform normal displacement constraint enforced by Lagrange
 *   multipliers and a global row enforced by Lagrange multipliers: both
 *   kinds of extra rows coexist in the same coupled KKT system.
 *
 * The tied nodes of the generalised cases are selected at run time: for
 * each process, the node with the smallest global true dof number among the
 * nodes it owns whose abscissa is positive, so that the tied degrees of
 * freedom are not handled by the elimination constraints of the problem.
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // magnitude of the imposed pressure at the end of the ramp
  constexpr const auto p_final = mfem_mgis::real(0.1);
  // the tied nodes: A lies on the right boundary (attribute 3) and B on the
  // top boundary (attribute 4). They are far apart in both directions, so
  // that any reasonable partition of the mesh between two processes splits
  // them
  constexpr const auto x_a = mfem_mgis::real(1.0);
  constexpr const auto y_a = mfem_mgis::real(0.25);
  constexpr const auto x_b = mfem_mgis::real(0.25);
  constexpr const auto y_b = mfem_mgis::real(1.0);
  // the value taken by the tied quantity u_x(A) - u_x(B) by the analytical
  // solution of the first load case at t = 1: imposing it makes the
  // constraint passive
  constexpr const auto d_passive = p_final * (x_a - x_b) / 8.0;
  // the value of the tied quantity in the second load case: the constraint
  // changes the solution
  constexpr const auto d_active = mfem_mgis::real(0.005);
  constexpr const auto nbsteps = mfem_mgis::size_type{10};

  /*!
   * \brief find the index of the mesh vertex located at the given coordinates
   * \param[in] mesh: mesh
   * \param[in] x: abscissa
   * \param[in] y: ordinate
   * \return the index of the vertex, -1 if no vertex is located at the given
   * coordinates
   */
  int findVertex(const mfem::Mesh& mesh,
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

  /*!
   * \brief select the nodes tied by the global rows whose columns span
   * several processes, see issue #572
   *
   * For each process, this function returns the coordinates of the
   * `per_rank` nodes it owns with the smallest global true dof number among
   * the nodes whose abscissa is positive: the abscissa of a node of the left
   * boundary is zero and the horizontal displacement of these nodes is
   * handled by the `ImposedNormalDisplacement` constraints of the test
   * problem, so tying their horizontal displacement would violate the
   * disjointness of the constraints. The selection is the same on all the
   * processes: the nodes are gathered and attributed to the process owning
   * their global true dof number, which is the prefix sum of the local true
   * sizes in process order.
   * \param[in] fed: finite element discretization
   * \param[in] per_rank: number of nodes selected per process
   * \return the selected nodes, in process order
   */
  std::vector<std::vector<std::pair<mfem_mgis::real, mfem_mgis::real>>>
  selectNodesPerRank(const mfem_mgis::FiniteElementDiscretization& fed,
                     const int per_rank) {
    auto result =
        std::vector<std::vector<std::pair<mfem_mgis::real, mfem_mgis::real>>>{};
#ifdef MFEM_USE_MPI
    if (fed.describesAParallelComputation()) {
      auto& mesh = fed.getMesh<true>();
      auto& fespace = fed.getFiniteElementSpace<true>();
      const auto comm = fespace.GetComm();
      const auto nranks = mfem_mgis::getMPISize(comm);
      // the local candidates: the global true dof number of the horizontal
      // displacement, the abscissa and the ordinate of each node with a
      // positive abscissa, sorted by global true dof number
      auto local = std::vector<mfem_mgis::real>{};
      local.reserve(3 * mesh.GetNV());
      for (int i = 0; i != mesh.GetNV(); ++i) {
        const auto& v = mesh.GetVertex(i);
        if (v[0] > 0) {
          local.push_back(static_cast<mfem_mgis::real>(
              fespace.GetGlobalTDofNumber(fespace.DofToVDof(i, 0))));
          local.push_back(v[0]);
          local.push_back(v[1]);
        }
      }
      const auto nl = static_cast<int>(local.size());
      auto indices = std::vector<int>(nl / 3);
      std::iota(indices.begin(), indices.end(), 0);
      std::sort(indices.begin(), indices.end(),
                [&local](const int a, const int b) {
                  return local[3 * a] < local[3 * b];
                });
      auto sorted = std::vector<mfem_mgis::real>(nl);
      for (auto k = 0; k != nl / 3; ++k) {
        for (auto c = 0; c != 3; ++c) {
          sorted[3 * k + c] = local[3 * indices[k] + c];
        }
      }
      // gather the candidates: one Allgatherv of (g, x, y) triples. NOTE:
      // the local mesh can contain vertices owned by other processes, hence
      // a candidate is attributed to the process owning its global true dof
      // number, not to the process listing it
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&nl, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto p = 0; p != nranks; ++p) {
        displs[p] = total;
        total += counts[p];
      }
      auto all = std::vector<mfem_mgis::real>(total);
      MPI_Allgatherv(sorted.data(), nl,
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type, all.data(),
                     counts.data(), displs.data(),
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type, comm);
      // the global true dof offsets: the prefix sum of the local true sizes
      // in process order
      const auto ltdof = fespace.GetTrueVSize();
      auto sizes = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, sizes.data(), 1, MPI_INT, comm);
      auto offsets = std::vector<long long>(nranks + 1, 0);
      for (auto p = 0; p != nranks; ++p) {
        offsets[p + 1] = offsets[p] + sizes[p];
      }
      // attribute the candidates to their owners and select the first ones
      // of each process: the candidates of a process are sorted by global
      // true dof number, hence the selection is the same on all the
      // processes
      auto per_owner = std::vector<std::vector<mfem_mgis::real>>(
          static_cast<std::size_t>(nranks));
      for (auto k = 0; k != total; k += 3) {
        const auto g = static_cast<long long>(all[k]);
        auto owner = -1;
        for (auto p = 0; (p != nranks) && (owner < 0); ++p) {
          if ((g >= offsets[p]) && (g < offsets[p + 1])) {
            owner = p;
          }
        }
        if (owner >= 0) {
          auto& list = per_owner[static_cast<std::size_t>(owner)];
          list.insert(list.end(), {all[k], all[k + 1], all[k + 2]});
        }
      }
      result.assign(static_cast<std::size_t>(nranks), {});
      for (auto p = 0; p != nranks; ++p) {
        auto& list = per_owner[static_cast<std::size_t>(p)];
        // sort the candidates by global true dof number and skip the
        // duplicates: a vertex shared by two processes is listed twice
        auto indices = std::vector<int>(static_cast<int>(list.size()) / 3);
        std::iota(indices.begin(), indices.end(), 0);
        std::sort(indices.begin(), indices.end(),
                  [&list](const int a, const int b) {
                    return list[3 * static_cast<std::size_t>(a)] <
                           list[3 * static_cast<std::size_t>(b)];
                  });
        long long previous = -1;
        for (const auto k : indices) {
          const auto g =
              static_cast<long long>(list[3 * static_cast<std::size_t>(k)]);
          if (g == previous) {
            continue;
          }
          previous = g;
          if (static_cast<int>(result[static_cast<std::size_t>(p)].size()) <
              per_rank) {
            result[static_cast<std::size_t>(p)].push_back(
                {list[3 * static_cast<std::size_t>(k) + 1],
                 list[3 * static_cast<std::size_t>(k) + 2]});
          }
        }
      }
      return result;
    }
#endif /* MFEM_USE_MPI */
    // in sequential computations, there is a single process
    auto& mesh = fed.getMesh<false>();
    auto& fespace = fed.getFiniteElementSpace<false>();
    auto candidates = std::vector<
        std::pair<int, std::pair<mfem_mgis::real, mfem_mgis::real>>>{};
    for (int i = 0; i != mesh.GetNV(); ++i) {
      const auto& v = mesh.GetVertex(i);
      if (v[0] > 0) {
        candidates.push_back({fespace.DofToVDof(i, 0), {v[0], v[1]}});
      }
    }
    std::sort(candidates.begin(), candidates.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    result.assign(1, {});
    for (auto k = 0; (k != static_cast<int>(candidates.size())) &&
                     (static_cast<int>(result[0].size()) < per_rank);
         ++k) {
      result[0].push_back(candidates[k].second);
    }
    return result;
  }  // end of selectNodesPerRank

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    return true;
  }  // end of addMaterial

  /*!
   * \brief return the L2 norm of the difference between the displacement and
   * the analytical solution, over all the processes
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \param[in] solution: analytical solution
   */
  mfem_mgis::real computeL2Error(
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      std::function<void(const mfem::Vector&, mfem::Vector&)> solution) {
    auto coefficient = mfem::VectorFunctionCoefficient(2, std::move(solution));
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    auto fed = problem.getFiniteElementDiscretization();
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      auto uh = mfem::ParGridFunction(&(fed.getFiniteElementSpace<true>()));
      uh.SetFromTrueDofs(u);
      return uh.ComputeL2Error(coefficient);
    }
#endif /* MFEM_USE_MPI */
    auto uh = mfem::GridFunction(&(fed.getFiniteElementSpace<false>()));
    uh.SetFromTrueDofs(u);
    return uh.ComputeL2Error(coefficient);
  }  // end of computeL2Error

  /*!
   * \brief check that the global rows are enforced at the solution and that
   * the Lagrange multipliers are finite
   * \param[in] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \param[in] c: the constraint owning the global rows
   * \return true on success
   */
  bool checkEnforcement(mgis::Context& ctx,
                        mfem_mgis::NonLinearEvolutionProblem& problem,
                        const mfem_mgis::unit_tests::TestParameters& parameters,
                        const GlobalRowTieConstraint& c) {
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    auto fed = problem.getFiniteElementDiscretization();
    const auto* const G = c.getGlobalRows().get();
    // the violation of the worst owned row and its imposed value: the
    // processes owning no row contribute zero
    auto violation = mfem_mgis::real{0};
    auto imposed = mfem_mgis::real{0};
    auto ok = 1;
    const auto check_row = [&violation, &imposed, &ok](
                               const mfem::SparseMatrix& G, const int r,
                               const mfem::Vector& u, const mfem::Vector& rhs) {
      auto value = mfem_mgis::real{0};
      for (int j = 0; j != G.RowSize(r); ++j) {
        value += G.GetRowEntries(r)[j] * u[G.GetRowColumns(r)[j]];
      }
      const auto d = rhs[r];
      const auto v = std::abs(value - d);
      if (v > violation) {
        violation = v;
        imposed = d;
      }
      ok = (v <= 1e-6 * std::abs(d) + 1e-10) ? ok : 0;
    };
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the tied quantities are recovered from the solution gathered in the
      // global true dof numbering: the global true dof numbering is the
      // prefix sum of the local true sizes in process order
      auto& fespace = fed.getFiniteElementSpace<true>();
      const auto ltdof = u.Size();
      const auto nranks = mfem_mgis::getMPISize(fespace.GetComm());
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    fespace.GetComm());
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto p = 0; p != nranks; ++p) {
        displs[p] = total;
        total += counts[p];
      }
      auto u_glob = mfem::Vector(total);
      MPI_Allgatherv(
          u.GetData(), ltdof, mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
          u_glob.GetData(), counts.data(), displs.data(),
          mfem::MPITypeMap<mfem_mgis::real>::mpi_type, fespace.GetComm());
      if (G != nullptr) {
        for (int r = 0; r != G->Height(); ++r) {
          check_row(*G, r, u_glob, c.getGlobalRowsRHS());
        }
      }
      // the processes owning the rows compute the violations: they are
      // reduced so that all the processes agree on the result
      auto all = violation;
      MPI_Allreduce(&violation, &all, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    fespace.GetComm());
      violation = all;
      auto all_imposed = imposed;
      MPI_Allreduce(&imposed, &all_imposed, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    fespace.GetComm());
      imposed = all_imposed;
      auto all_ok = ok;
      MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, fespace.GetComm());
      ok = all_ok;
    } else
#endif /* MFEM_USE_MPI */
    {
      if (G != nullptr) {
        for (int r = 0; r != G->Height(); ++r) {
          check_row(*G, r, u, c.getGlobalRowsRHS());
        }
      }
    }
    mfem_mgis::getOutputStream() << "global rows violation: " << violation
                                 << " (imposed value: " << imposed << ")\n";
    if (ok == 0) {
      mfem_mgis::getErrorStream()
          << "the global rows are not enforced: the violation is " << violation
          << "\n";
      return false;
    }
    // the Lagrange multipliers must be finite: this exercises the recovery
    // path, which skips the extra rows of the constraints, see issue #572
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return false;
    }
    for (auto k = 0; k != lambda.Size(); ++k) {
      if (!std::isfinite(lambda(k))) {
        mfem_mgis::getErrorStream()
            << "the Lagrange multipliers must be finite\n";
        return false;
      }
    }
    return true;
  }  // end of checkEnforcement

  /*!
   * \brief run one load case
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] d_final: value of the right-hand side of the global row at
   * t = 1
   * \param[in] check_analytical: true if the solution must be compared with
   * the analytical solution of the associated linear elasticity problem
   * \return true on success
   */
  bool runLoadCase(mgis::Context& ctx,
                   const mfem_mgis::unit_tests::TestParameters& parameters,
                   const mfem_mgis::real d_final,
                   const bool check_analytical) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    // boundary condition: a uniform pressure is imposed on the top boundary
    // (attribute 4)
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }, true)) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the bottom boundary
    //   (attribute 1) and on the left boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed. They are enforced by
    //   elimination
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    if (check_analytical) {
      // - the normal displacement is uniform on the top boundary (attribute
      //   4). This is the eliminated coarse-row constraint of the
      //   mixed-strategy problem: its coarse coupling is part of the
      //   elimination operator, while the global row of the next constraint
      //   is part of the coupled KKT system, see issue #572
      auto uniform_c =
          mfem_mgis::ConstraintFactory::get().generate(
              ctx, "UniformNormalDisplacement",
              problem.getFiniteElementDiscretization(),
              mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                                    {"Strategy", "Elimination"}}) |
          or_die;
      problem.addBoundaryCondition(ctx, std::move(uniform_c)) | or_die;
    }
    // - the horizontal displacement of the nodes A and B is tied through a
    //   global row, see issue #572. The constraint is enforced by Lagrange
    //   multipliers
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        problem.getFiniteElementDiscretization(),
        std::vector<GlobalRowTieConstraint::Row>{GlobalRowTieConstraint::Row{
            .nodes = {GlobalRowTieConstraint::TiedNode{x_a, y_a, 1.0},
                      GlobalRowTieConstraint::TiedNode{x_b, y_b, -1.0}},
            .d_final = d_final}});
    tie_c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    problem.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the test requires the global row to span several processes, else
      // the remote part of the row and the off-diagonal assembly of the
      // coupled KKT system would not be exercised
      auto local = (tie->maxOwners() >= 2) ? 1 : 0;
      auto any = 0;
      MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (any == 0) {
        mfem_mgis::getErrorStream()
            << "the global row does not span several processes\n";
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // the prediction takes the constraints into account, with their
    // strategies: for this linear problem the constrained prediction is the
    // exact solution of the constrained linear problem
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the prediction is exact: the Newton iterations converge at the first
      // iteration. The check is skipped in parallel computations, where the
      // iteration count is not comparable to the sequential one
      if ((parameters.parallel == 0) && (r.iterations != 0)) {
        mfem_mgis::getErrorStream()
            << "the prediction should take the constraints into account "
               "(number of Newton iterations: "
            << r.iterations << ")\n";
        return false;
      }
      // the global row is enforced and the Lagrange multipliers are finite
      if (!checkEnforcement(ctx, problem, parameters, *tie)) {
        return false;
      }
      if (check_analytical) {
        // comparing the solution with the analytical solution of the
        // associated linear elasticity problem for lambda = mu = 1: the
        // horizontal stress vanishes, the vertical stress on the top
        // boundary is -p, the horizontal strain is p / 8 and the vertical
        // strain is -3 p / 8
        const auto p = p_final * t;
        const auto err = computeL2Error(
            problem, parameters,
            [p](const mfem::Vector& x, mfem::Vector& v) noexcept {
              v[0] = (p / 8.0) * x[0];
              v[1] = -(3.0 * p / 8.0) * x[1];
            });
        mfem_mgis::getOutputStream()
            << "step " << i + 1 << ": p = " << p
            << ", L2 error on the displacement: " << err << "\n";
        if (err > 1e-8 * p) {
          mfem_mgis::getErrorStream()
              << "the solution does not match the analytical one (L2 error: "
              << err << ")\n";
          return false;
        }
      }
    }
    return true;
  }  // end of runLoadCase

  /*!
   * \brief build the test problem: a unit square in the hypothesis of plane
   * strain submitted to a compressive pressure on the top boundary
   * (attribute 4), the normal displacement being constrained on the bottom
   * and on the left boundaries through constraints enforced by elimination,
   * which removes the rigid body modes and makes the problem well posed
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return the problem, invalid on failure
   */
  std::optional<mfem_mgis::NonLinearEvolutionProblem> buildTestProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }, true) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    return problem;
  }  // end of buildTestProblem

  /*!
   * \brief set the linear solver and the solver parameters of the problem
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool setSolver(mgis::Context& ctx,
                 mfem_mgis::NonLinearEvolutionProblem& problem,
                 const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return true;
  }  // end of setSolver

  /*!
   * \brief run the case with several global rows per constraint, see
   * issue #572
   *
   * The constraint exposes two global rows, each tying a pair of nodes: in
   * parallel computations the pairs lie on distinct processes and each row
   * is owned by the process owning its first node, in sequential computations
   * the rows are local. The tied displacements are imposed: the constraint
   * changes the solution and its enforcement is checked directly.
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool runMultiRowCase(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildTestProblem(ctx, parameters) | or_die;
    // in parallel computations, the two rows tie the first and the second
    // candidates of the processes 0 and 1; in sequential computations, they
    // tie the first two pairs of candidates of the single process
    auto per_rank = 4;
#ifdef MFEM_USE_MPI
    const auto in_parallel = parameters.parallel != 0;
    if (in_parallel) {
      per_rank = 2;
    }
#endif /* MFEM_USE_MPI */
    auto selection =
        selectNodesPerRank(problem.getFiniteElementDiscretization(), per_rank);
#ifdef MFEM_USE_MPI
    if (in_parallel) {
      if (mfem_mgis::getMPISize(MPI_COMM_WORLD) < 2) {
        mfem_mgis::getErrorStream()
            << "the case with several global rows requires at least two "
               "processes\n";
        return false;
      }
      for (const auto p : {0, 1}) {
        if (selection[p].size() < 2) {
          mfem_mgis::getErrorStream()
              << "the selection requires two nodes per process\n";
          return false;
        }
      }
    } else
#endif /* MFEM_USE_MPI */
    {
      if (selection[0].size() < 4) {
        mfem_mgis::getErrorStream()
            << "the selection requires four nodes per process\n";
        return false;
      }
    }
    const auto make_row =
        [](const std::pair<mfem_mgis::real, mfem_mgis::real>& a,
           const std::pair<mfem_mgis::real, mfem_mgis::real>& b,
           const mfem_mgis::real d) {
          return GlobalRowTieConstraint::Row{
              .nodes = {GlobalRowTieConstraint::TiedNode{a.first, a.second,
                                                         1.0},
                        GlobalRowTieConstraint::TiedNode{b.first, b.second,
                                                         -1.0}},
              .d_final = d};
        };
    auto rows = std::vector<GlobalRowTieConstraint::Row>{};
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the first row ties the first candidates of the processes 0 and 1 and
      // the second row the second ones: each row spans two processes and is
      // owned by the process owning its first node
      rows.push_back(make_row(selection[0][0], selection[1][0], d_active));
      rows.push_back(
          make_row(selection[1][1], selection[0][1], 0.75 * d_active));
    } else
#endif /* MFEM_USE_MPI */
    {
      rows.push_back(make_row(selection[0][0], selection[0][1], d_active));
      rows.push_back(
          make_row(selection[0][2], selection[0][3], 0.75 * d_active));
    }
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        problem.getFiniteElementDiscretization(), std::move(rows));
    tie_c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    problem.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the test requires the global rows to span several processes, else
      // the remote parts of the rows and the off-diagonal assembly of the
      // coupled KKT system would not be exercised
      auto local = (tie->maxOwners() >= 2) ? 1 : 0;
      auto any = 0;
      MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (any == 0) {
        mfem_mgis::getErrorStream()
            << "the global rows do not span several processes\n";
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    setSolver(ctx, problem, parameters) | or_die;
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the global rows are enforced and the Lagrange multipliers are finite
      if (!checkEnforcement(ctx, problem, parameters, *tie)) {
        return false;
      }
    }
    return true;
  }  // end of runMultiRowCase

  /*!
   * \brief run the case with a global row whose columns span several
   * processes, see issue #572
   *
   * The constraint exposes a single global row tying the horizontal
   * displacements of three nodes lying on three distinct processes: this is
   * the configuration which exposed the bug in the interleaved numbering of
   * the remote multiplier rows, fixed by commit 48ee1866a1. The tied
   * displacement is imposed: the constraint changes the solution and its
   * enforcement is checked directly. The case is skipped when the computation
   * does not run on at least three processes.
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool runThreeRankCase(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto run = false;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      run = mfem_mgis::getMPISize(MPI_COMM_WORLD) >= 3;
    }
#endif /* MFEM_USE_MPI */
    if (!run) {
      mfem_mgis::getOutputStream()
          << "the case with a global row spanning three processes requires "
             "parallel computations on at least three processes: skipped\n";
      return true;
    }
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildTestProblem(ctx, parameters) | or_die;
    auto selection =
        selectNodesPerRank(problem.getFiniteElementDiscretization(), 1);
    for (const auto& candidates : selection) {
      if (candidates.empty()) {
        mfem_mgis::getErrorStream()
            << "the selection requires one node per process\n";
        return false;
      }
    }
    // the row ties the first candidate of the three first processes: its
    // columns are owned by three distinct processes and the row is owned by
    // the process owning its first node
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        problem.getFiniteElementDiscretization(),
        std::vector<GlobalRowTieConstraint::Row>{GlobalRowTieConstraint::Row{
            .nodes = {GlobalRowTieConstraint::TiedNode{
                          selection[0][0].first, selection[0][0].second, 1.0},
                      GlobalRowTieConstraint::TiedNode{
                          selection[1][0].first, selection[1][0].second, -1.0},
                      GlobalRowTieConstraint::TiedNode{
                          selection[2][0].first, selection[2][0].second, -1.0}},
            .d_final = d_active}});
    tie_c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    problem.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    // the test requires the global row to span three processes
    auto local = (tie->maxOwners() >= 3) ? 1 : 0;
    auto any = 0;
    MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any == 0) {
      mfem_mgis::getErrorStream()
          << "the global row does not span three processes\n";
      return false;
    }
#endif /* MFEM_USE_MPI */
    setSolver(ctx, problem, parameters) | or_die;
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the global row is enforced and the Lagrange multipliers are finite
      if (!checkEnforcement(ctx, problem, parameters, *tie)) {
        return false;
      }
    }
    return true;
  }  // end of runThreeRankCase

  /*!
   * \brief run the case with tie rows and global rows in the same problem,
   * see issue #572
   *
   * The normal displacement is uniform on the top boundary and enforced by
   * Lagrange multipliers: in parallel computations its coarse couplings are
   * tied by tie rows with global columns. The horizontal displacement of the
   * nodes A and B is tied through a global row enforced by Lagrange
   * multipliers: both kinds of extra rows coexist in the same coupled KKT
   * system. The right-hand side of the global row is the value taken by the
   * tied quantity by the analytical solution of the associated linear
   * elasticity problem, hence the constraints are satisfied passively and
   * the solution is compared with the analytical one.
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool runMixedCase(mgis::Context& ctx,
                    const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildTestProblem(ctx, parameters) | or_die;
    // the normal displacement is uniform on the top boundary (attribute 4)
    // and enforced by Lagrange multipliers
    auto uniform_c =
        mfem_mgis::ConstraintFactory::get().generate(
            ctx, "UniformNormalDisplacement",
            problem.getFiniteElementDiscretization(),
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                                  {"Strategy", "LagrangeMultipliers"}}) |
        or_die;
    auto* const uniform_ptr =
        dynamic_cast<mfem_mgis::UniformNormalDisplacementConstraint*>(
            uniform_c.get());
    problem.addBoundaryCondition(ctx, std::move(uniform_c)) | or_die;
    // the horizontal displacement of the nodes A and B is tied through a
    // global row enforced by Lagrange multipliers
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        problem.getFiniteElementDiscretization(),
        std::vector<GlobalRowTieConstraint::Row>{GlobalRowTieConstraint::Row{
            .nodes = {GlobalRowTieConstraint::TiedNode{x_a, y_a, 1.0},
                      GlobalRowTieConstraint::TiedNode{x_b, y_b, -1.0}},
            .d_final = d_passive}});
    tie_c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    problem.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the test requires the global row to span several processes, else
      // the remote part of the row and the off-diagonal assembly of the
      // coupled KKT system would not be exercised
      auto local = (tie->maxOwners() >= 2) ? 1 : 0;
      auto any = 0;
      MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (any == 0) {
        mfem_mgis::getErrorStream()
            << "the global row does not span several processes\n";
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    setSolver(ctx, problem, parameters) | or_die;
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the global row is enforced and the Lagrange multipliers are finite
      if (!checkEnforcement(ctx, problem, parameters, *tie)) {
        return false;
      }
      // the constraints are passive: the common normal displacement matches
      // the analytical value -3 p / 8 and the solution matches the
      // analytical solution of the associated linear elasticity problem
      const auto p = p_final * t;
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      const auto c = uniform_ptr->getUniformNormalDisplacement(u);
      const auto c_ref = -(3.0 * p / 8.0);
      const auto c_err = std::abs(c - c_ref);
      mfem_mgis::getOutputStream() << "step " << i + 1 << ": p = " << p
                                   << ", common normal displacement: " << c
                                   << " (analytical: " << c_ref << ")\n";
      if (c_err > 1e-8 * std::abs(c_ref) + 1e-14) {
        mfem_mgis::getErrorStream()
            << "the common normal displacement does not match the analytical "
               "one\n";
        return false;
      }
      const auto err =
          computeL2Error(problem, parameters,
                         [p](const mfem::Vector& x, mfem::Vector& v) noexcept {
                           v[0] = (p / 8.0) * x[0];
                           v[1] = -(3.0 * p / 8.0) * x[1];
                         });
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": L2 error on the displacement: " << err
          << "\n";
      if (err > 1e-8 * p) {
        mfem_mgis::getErrorStream()
            << "the solution does not match the analytical one (L2 error: "
            << err << ")\n";
        return false;
      }
    }
    return true;
  }  // end of runMixedCase

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  try {
    // the first load case: the global row is passive and the solution is the
    // analytical one; the problem mixes the eliminated coarse-row constraint
    // and the global row enforced by Lagrange multipliers
    success = runLoadCase(ctx, parameters, d_passive, true);
    // the second load case: the global row changes the solution and its
    // enforcement is checked directly
    success = runLoadCase(ctx, parameters, d_active, false) && success;
    // the third case: several global rows per constraint, see issue #572
    success = runMultiRowCase(ctx, parameters) && success;
    // the fourth case: a global row whose columns span three processes, see
    // issue #572. The case is skipped when the computation does not run on
    // at least three processes
    success = runThreeRankCase(ctx, parameters) && success;
    // the fifth case: tie rows and global rows in the same problem, see
    // issue #572
    success = runMixedCase(ctx, parameters) && success;
  } catch (const std::exception& e) {
    mfem_mgis::getErrorStream() << e.what() << "\n";
    success = false;
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}