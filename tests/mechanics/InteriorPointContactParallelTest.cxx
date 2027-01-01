/*!
 * \file   tests/mechanics/InteriorPointContactParallelTest.cxx
 * \brief  Tests of the parallel extended route of the contact-friction
 * SOCCP resolution (issue #599, stage 2):
 * on two processes, the parallel coupled system (interleaved ordering and
 * column map) assembled from the processor-local data must drive the
 * Mehrotra iteration to the same solution as the sequential extended route
 * on the global problem, including the process owning no local contact row
 * (the contact localized on the other process: empty cone blocks, uniform
 * collective calls). The resolution of the condensed problem must give the
 * same solution
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactModel.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#include <mfem/linalg/mumps.hpp>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/solvers.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  constexpr int m = 4;  // global primary dofs
  constexpr int n = 2;  // global contact nodes
  constexpr int d = 2;  // cone dimension

  // the global structural tangent: unit-dominant with couplings across the
  // partition (dof 1 with dof 2, dof 0 with dof 3) and within it (dof 0
  // with dof 1), so that the off-diagonal block of the parallel coupled
  // system is not empty
  mfem::SparseMatrix makeGlobalA() {
    mfem::SparseMatrix A(m, m);
    for (int i = 0; i != m; ++i) {
      A.Add(i, i, 2.0);
    }
    A.Add(0, 1, -0.5);
    A.Add(1, 0, -0.5);
    A.Add(1, 2, -0.3);
    A.Add(2, 1, -0.3);
    A.Add(0, 3, -0.1);
    A.Add(3, 0, -0.1);
    A.Finalize();
    return A;
  }

  // the global rescaled contact rows: one block of d rows per node, acting
  // on the d primary dofs of the node (the fast path of the parallel
  // assembler: the contact couplings are diagonal on the owner rank)
  mfem::SparseMatrix makeGlobalBt() {
    mfem::SparseMatrix B(n * d, m);
    for (int i = 0; i != n; ++i) {
      B.Add(i * d + 0, i * d + 0, 1.0);
      B.Add(i * d + 1, i * d + 0, 0.3);
      B.Add(i * d + 1, i * d + 1, -0.4);
    }
    B.Finalize();
    return B;
  }

  mfem::Vector makeVector(const std::vector<real>& v) {
    mfem::Vector x(v.size());
    for (std::size_t k = 0; k != v.size(); ++k) {
      x[k] = v[k];
    }
    return x;
  }

}  // namespace

struct InteriorPointContactParallelTest final : public tfel::tests::TestCase {
  InteriorPointContactParallelTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointContactParallelTest") {}

  tfel::tests::TestResult execute() override {
    this->testTwoRanksAgreement();
    this->testZeroNodeRank();
    this->testCondensedProblem(4);
    this->testCondensedProblem(2);
    this->testUselessCondensation();
    return this->result;
  }

 private:
  // the two processes run the parallel model on the processor-local data
  // and must reach the solution of the sequential extended route on the
  // global problem
  void testTwoRanksAgreement() {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    // the test is registered with mpirun -n 2 only: reaching the assertion
    // below means the binary was run directly
    TFEL_TESTS_ASSERT(size == 2);
    const auto A = makeGlobalA();
    const auto B_t = makeGlobalBt();
    const auto res = makeVector({0.1, -0.2, 0.15, -0.05});
    const auto w_t = makeVector({0.3, -0.1, -0.2, 0.4});
    // the sequential reference: the extended route on the global problem,
    // run on both processes (deterministic): the solution is global, the
    // local layout of rank r is the block r of it (the primary dofs 2r, 2r+1
    // and the contact node r)
    {
      auto ctx = Context{};
      const InteriorPointContactExtendedModel seq_model(A, B_t, res, w_t, n, d);
      const auto r_seq =
          InteriorPointContact::solve(ctx, seq_model, n, d, 1e-10);
      TFEL_TESTS_ASSERT(r_seq.converged);
      const auto m_loc = m / size;
      // the local data of this process: the primary dofs are numbered in
      // the local true dof numbering (the convention of
      // `enforcement.primaryDofs`: the column map of the assembler shifts
      // them to the global numbering by the global column offset of the
      // process): this process owns the local positions 0 and 1
      const std::vector<int> local_primary = {0, 1};
      // the local block of the structural tangent: the rows and the columns
      // 2r, 2r+1 are local, the couplings with the dofs of the other rank
      // live in the off-diagonal block through the column map
      HYPRE_BigInt row_starts[2] = {2 * rank, 2 * rank + 2};
      // the parallel matrix takes the ownership of the diagonal and
      // off-diagonal blocks (own_diag_offd): they are heap-allocated
      auto* diag = new mfem::SparseMatrix(2, 2);
      auto* offd = new mfem::SparseMatrix(2, 2);
      if (rank == 0) {
        // the dofs 0 and 1: dof 0 couples with dof 1 (local) and dof 3
        // (cmap position 1), dof 1 with dof 0 (local) and dof 2 (cmap
        // position 0)
        diag->Add(0, 0, 2.0);
        diag->Add(0, 1, -0.5);
        diag->Add(1, 0, -0.5);
        diag->Add(1, 1, 2.0);
        diag->Finalize();
        offd->Add(0, 1, -0.1);
        offd->Add(1, 0, -0.3);
        offd->Finalize();
      } else {
        // the dofs 2 and 3: dof 2 couples with dof 1 (cmap position 1),
        // dof 3 with dof 0 (cmap position 0); no local coupling
        diag->Add(0, 0, 2.0);
        diag->Add(1, 1, 2.0);
        diag->Finalize();
        offd->Add(0, 1, -0.3);
        offd->Add(1, 0, -0.1);
        offd->Finalize();
      }
      // the column map is borrowed by the parallel matrix: it must outlive
      // it (the A20 pattern)
      std::vector<HYPRE_BigInt> cmap = (rank == 0)
                                           ? std::vector<HYPRE_BigInt>{2, 3}
                                           : std::vector<HYPRE_BigInt>{0, 1};
      const mfem::HypreParMatrix A_par(MPI_COMM_WORLD, m, m, row_starts,
                                       row_starts, diag, offd, cmap.data(),
                                       true);
      // the local contact rows: the node r acts on the local dofs 0 and 1
      mfem::SparseMatrix B_t_loc(d, m_loc);
      B_t_loc.Add(0, 0, 1.0);
      B_t_loc.Add(1, 0, 0.3);
      B_t_loc.Add(1, 1, -0.4);
      B_t_loc.Finalize();
      mfem::Vector res_loc(m_loc), w_t_loc(d);
      for (int k = 0; k != m_loc; ++k) {
        res_loc[k] = res[rank * m_loc + k];
      }
      for (int k = 0; k != d; ++k) {
        w_t_loc[k] = w_t[rank * d + k];
      }
      mfem::MUMPSSolver ls(MPI_COMM_WORLD);
      auto par_ctx = Context{};
      const InteriorPointContactParallelModel model(
          par_ctx, MPI_COMM_WORLD, A_par, B_t_loc, res_loc, w_t_loc,
          local_primary, /*n_loc=*/1, d, ls);
      // the step length is the same on the two processes
      TFEL_TESTS_CHECK(
          std::abs(model.reduceStepLength((rank == 0) ? 0.5 : 0.25) - 0.25) <
          1e-14);
      // an error of the second process on its kinematic equation is seen by the
      // stopping test of both processes
      {
        auto r = mfem::Vector(static_cast<int>(model.stateSize()));
        r = 0.0;
        r[m_loc] = (rank == 0) ? 0.0 : 2.0;
        auto primary = real{};
        auto comp = real{};
        auto nonsmooth = real{};
        auto norm2 = real{};
        auto norm3 = real{};
        model.stoppingBlocks(r, primary, comp, nonsmooth, norm2, norm3);
        TFEL_TESTS_CHECK(std::abs(primary - 2) < 1e-14);
      }
      const auto r_par =
          InteriorPointContact::solve(par_ctx, model, 1, d, 1e-10);
      TFEL_TESTS_ASSERT(r_par.converged);
      // the local blocks are gathered in the global layout and compared
      // against the global sequential solution
      std::vector<real> du_p(m), rt_p(n * d), wt_p(n * d), s_p(n);
      MPI_Allgather(r_par.du.GetData(), m_loc, mfem_mgis::mpi_type<real>,
                    du_p.data(), m_loc, mfem_mgis::mpi_type<real>,
                    MPI_COMM_WORLD);
      MPI_Allgather(r_par.rt.GetData(), d, mfem_mgis::mpi_type<real>,
                    rt_p.data(), d, mfem_mgis::mpi_type<real>, MPI_COMM_WORLD);
      MPI_Allgather(r_par.wt.GetData(), d, mfem_mgis::mpi_type<real>,
                    wt_p.data(), d, mfem_mgis::mpi_type<real>, MPI_COMM_WORLD);
      MPI_Allgather(r_par.s.GetData(), 1, mfem_mgis::mpi_type<real>, s_p.data(),
                    1, mfem_mgis::mpi_type<real>, MPI_COMM_WORLD);
      for (int i = 0; i != m; ++i) {
        TFEL_TESTS_CHECK(std::abs(du_p[i] - r_seq.du[i]) < 1e-6);
      }
      for (int i = 0; i != n * d; ++i) {
        TFEL_TESTS_CHECK(std::abs(rt_p[i] - r_seq.rt[i]) < 1e-6);
        TFEL_TESTS_CHECK(std::abs(wt_p[i] - r_seq.wt[i]) < 1e-6);
      }
      for (int i = 0; i != n; ++i) {
        TFEL_TESTS_CHECK(std::abs(s_p[i] - r_seq.s[i]) < 1e-6);
      }
    }
  }  // end of testTwoRanksAgreement

  // a parallel process owning no local contact row (the contact is
  // localized on the other process): the process must run the driver with
  // empty cone blocks, the reductions of the barrier and of the stopping
  // test keeping the control flow uniform across the processes (the
  // MPI_ERR_TRUNCATE defect: a process bailing out before the collectives
  // desynchronized them). The solution must agree with the sequential
  // extended route on the global problem with the single contact node
  void testZeroNodeRank() {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    TFEL_TESTS_ASSERT(size == 2);
    const auto A = makeGlobalA();
    // the global problem with the single contact node (node 0, acting on
    // the dofs 0 and 1, owned by the first process)
    const int n_loc_global = 1;
    mfem::SparseMatrix B_t_1(d, m);
    B_t_1.Add(0, 0, 1.0);
    B_t_1.Add(1, 0, 0.3);
    B_t_1.Add(1, 1, -0.4);
    B_t_1.Finalize();
    const auto res = makeVector({0.1, -0.2, 0.15, -0.05});
    const auto w_t = makeVector({0.3, -0.1});
    // the sequential reference: the extended route on the global problem,
    // run on both processes (deterministic)
    {
      auto ctx = Context{};
      const InteriorPointContactExtendedModel seq_model(A, B_t_1, res, w_t,
                                                        n_loc_global, d);
      const auto r_seq =
          InteriorPointContact::solve(ctx, seq_model, n_loc_global, d, 1e-10);
      TFEL_TESTS_ASSERT(r_seq.converged);
      const auto m_loc = m / size;
      // the local data of this process: the first process owns the contact
      // node, the second one owns no contact row
      const std::vector<int> local_primary = {0, 1};
      HYPRE_BigInt row_starts[2] = {2 * rank, 2 * rank + 2};
      auto* diag = new mfem::SparseMatrix(2, 2);
      auto* offd = new mfem::SparseMatrix(2, 2);
      if (rank == 0) {
        diag->Add(0, 0, 2.0);
        diag->Add(0, 1, -0.5);
        diag->Add(1, 0, -0.5);
        diag->Add(1, 1, 2.0);
        diag->Finalize();
        offd->Add(0, 1, -0.1);
        offd->Add(1, 0, -0.3);
        offd->Finalize();
      } else {
        diag->Add(0, 0, 2.0);
        diag->Add(1, 1, 2.0);
        diag->Finalize();
        offd->Add(0, 1, -0.3);
        offd->Add(1, 0, -0.1);
        offd->Finalize();
      }
      std::vector<HYPRE_BigInt> cmap = (rank == 0)
                                           ? std::vector<HYPRE_BigInt>{2, 3}
                                           : std::vector<HYPRE_BigInt>{0, 1};
      const mfem::HypreParMatrix A_par(MPI_COMM_WORLD, m, m, row_starts,
                                       row_starts, diag, offd, cmap.data(),
                                       true);
      // the local contact rows: the node rows on the first process, empty
      // rows on the second one (zero local contact nodes)
      const int n_loc = (rank == 0) ? 1 : 0;
      mfem::SparseMatrix B_t_loc(n_loc * d, m_loc);
      if (rank == 0) {
        B_t_loc.Add(0, 0, 1.0);
        B_t_loc.Add(1, 0, 0.3);
        B_t_loc.Add(1, 1, -0.4);
      }
      B_t_loc.Finalize();
      mfem::Vector res_loc(m_loc), w_t_loc(n_loc * d);
      for (int k = 0; k != m_loc; ++k) {
        res_loc[k] = res[rank * m_loc + k];
      }
      if (rank == 0) {
        w_t_loc[0] = w_t[0];
        w_t_loc[1] = w_t[1];
      }
      mfem::MUMPSSolver ls(MPI_COMM_WORLD);
      auto par_ctx = Context{};
      const InteriorPointContactParallelModel model(
          par_ctx, MPI_COMM_WORLD, A_par, B_t_loc, res_loc, w_t_loc,
          local_primary, n_loc, d, ls);
      const auto r_par =
          InteriorPointContact::solve(par_ctx, model, n_loc, d, 1e-10);
      // the process owning no contact row must converge as well: its
      // collective calls are uniform with the other process's
      TFEL_TESTS_ASSERT(r_par.converged);
      // the local blocks are gathered in the global layout (the contact
      // blocks live on the first process only) and compared against the
      // global sequential solution
      std::vector<real> du_p(m);
      MPI_Allgather(r_par.du.GetData(), m_loc, mfem_mgis::mpi_type<real>,
                    du_p.data(), m_loc, mfem_mgis::mpi_type<real>,
                    MPI_COMM_WORLD);
      std::vector<real> rt_p(d), wt_p(d), s_p(1);
      const int snd = (rank == 0) ? d : 0;
      const std::vector<int> rcv = {d, 0};
      const std::vector<int> disp = {0, d};
      MPI_Allgatherv(r_par.rt.GetData(), snd, mfem_mgis::mpi_type<real>,
                     rt_p.data(), rcv.data(), disp.data(),
                     mfem_mgis::mpi_type<real>, MPI_COMM_WORLD);
      MPI_Allgatherv(r_par.wt.GetData(), snd, mfem_mgis::mpi_type<real>,
                     wt_p.data(), rcv.data(), disp.data(),
                     mfem_mgis::mpi_type<real>, MPI_COMM_WORLD);
      MPI_Allgatherv(r_par.s.GetData(), (rank == 0) ? 1 : 0,
                     mfem_mgis::mpi_type<real>, s_p.data(),
                     std::vector<int>{1, 0}.data(),
                     std::vector<int>{0, 1}.data(), mfem_mgis::mpi_type<real>,
                     MPI_COMM_WORLD);
      for (int i = 0; i != m; ++i) {
        TFEL_TESTS_CHECK(std::abs(du_p[i] - r_seq.du[i]) < 1e-6);
      }
      for (int i = 0; i != n_loc_global * d; ++i) {
        TFEL_TESTS_CHECK(std::abs(rt_p[i] - r_seq.rt[i]) < 1e-6);
        TFEL_TESTS_CHECK(std::abs(wt_p[i] - r_seq.wt[i]) < 1e-6);
      }
      TFEL_TESTS_CHECK(std::abs(s_p[0] - r_seq.s[0]) < 1e-6);
    }
  }  // end of testZeroNodeRank

  // stiffness of a grid of springs with 4 nodes along the contact and `layers`
  // nodes in the depth, the first layer being the one of the contact nodes. The
  // last layer is only held by its own stiffness, which is not symmetric
  static mfem::SparseMatrix makeGrid(const int layers) {
    constexpr auto width = 4;
    mfem::SparseMatrix A(width * layers * d, width * layers * d);
    const auto add_spring = [&A](const int a, const int b) {
      for (int k = 0; k != d; ++k) {
        A.Add(a * d + k, a * d + k, 1.0 + 0.5 * k);
        A.Add(b * d + k, b * d + k, 1.0 + 0.5 * k);
        A.Add(a * d + k, b * d + k, -1.0 - 0.5 * k);
        A.Add(b * d + k, a * d + k, -1.0 - 0.5 * k);
      }
    };
    for (int j = 0; j != layers; ++j) {
      for (int i = 0; i != width; ++i) {
        const auto node = j * width + i;
        if (i + 1 != width) {
          add_spring(node, node + 1);
        }
        if (j + 1 != layers) {
          add_spring(node, node + width);
        } else {
          A.Add(node * d, node * d, 2.0);
          A.Add(node * d + 1, node * d + 1, 3.0);
          A.Add(node * d, node * d + 1, 0.5);
          A.Add(node * d + 1, node * d, -0.2);
        }
      }
    }
    A.Finalize();
    return A;
  }

  // rows of a matrix owned by this process
  static mfem::HypreParMatrix distribute(mfem::SparseMatrix& A,
                                         std::array<HYPRE_BigInt, 2>& rows) {
    auto offsets = std::vector<int>{0};
    auto columns = std::vector<HYPRE_BigInt>{};
    auto values = std::vector<real>{};
    for (auto i = rows[0]; i != rows[1]; ++i) {
      for (int k = 0; k != A.RowSize(i); ++k) {
        columns.push_back(A.GetRowColumns(i)[k]);
        values.push_back(A.GetRowEntries(i)[k]);
      }
      offsets.push_back(static_cast<int>(columns.size()));
    }
    return mfem::HypreParMatrix(MPI_COMM_WORLD,
                                static_cast<int>(rows[1] - rows[0]), A.Height(),
                                A.Width(), offsets.data(), columns.data(),
                                values.data(), rows.data(), rows.data());
  }

  // the resolution of the condensed problem gives the solution of the coupled
  // system. The first contact node sticks, the two following ones slide in
  // opposite directions and the last one takes off
  // \param[in] nodes: number of contact nodes of the first process: 4 (the
  // second process has no contact node) or 2
  void testCondensedProblem(const int nodes) {
    constexpr auto number_of_nodes = 4;
    const auto rank = getMPIRank(MPI_COMM_WORLD);
    auto A = makeGrid(5);
    mfem::SparseMatrix B_t(number_of_nodes * d, A.Width());
    mfem::Vector res(A.Height());
    res = 0.0;
    const auto w_t = makeVector({-0.3, 0.0, -0.3, 0.0, -0.3, -0.4, 0.9, 0.0});
    for (int i = 0; i != number_of_nodes; ++i) {
      B_t.Add(i * d, i * d + 1, 1.0);
      B_t.Add(i * d + 1, i * d, 0.4);
      res[(16 + i) * d] = -0.02 * i;
    }
    B_t.Finalize();
    auto ctx = Context{};
    const InteriorPointContactExtendedModel model(A, B_t, res, w_t,
                                                  number_of_nodes, d);
    const auto reference =
        InteriorPointContact::solve(ctx, model, number_of_nodes, d, 1e-12);
    TFEL_TESTS_ASSERT(reference.converged);
    // the first process owns the first nodes of the contact
    const auto limit = nodes == number_of_nodes ? 20 : nodes * d;
    auto dofs = std::array<HYPRE_BigInt, 2>{rank == 0 ? 0 : limit,
                                            rank == 0 ? limit : A.Height()};
    const auto first_node = rank == 0 ? 0 : nodes;
    const auto last_node = rank == 0 ? nodes : number_of_nodes;
    const auto parallel_A = distribute(A, dofs);
    mfem::SparseMatrix local_B_t((last_node - first_node) * d,
                                 static_cast<int>(dofs[1] - dofs[0]));
    mfem::Vector local_w_t((last_node - first_node) * d);
    for (int i = first_node * d; i != last_node * d; ++i) {
      for (int k = 0; k != B_t.RowSize(i); ++k) {
        local_B_t.Add(i - first_node * d,
                      B_t.GetRowColumns(i)[k] - static_cast<int>(dofs[0]),
                      B_t.GetRowEntries(i)[k]);
      }
      local_w_t[i - first_node * d] = w_t[i];
    }
    local_B_t.Finalize();
    mfem::Vector local_res(static_cast<int>(dofs[1] - dofs[0]));
    std::copy(res.begin() + dofs[0], res.begin() + dofs[1], local_res.begin());
    auto r = InteriorPointContact::Result{};
    TFEL_TESTS_ASSERT(InteriorPointContactResolution::solveCondensedProblem(
        ctx, parallel_A, local_B_t, local_res, local_w_t, d, 1e-12,
        InteriorPointContact::Parameters{}, false, 300, r));
    TFEL_TESTS_ASSERT(r.converged);
    const auto check = [this](const mfem::Vector& local_values,
                              const mfem::Vector& values, const auto first) {
      for (int i = 0; i != local_values.Size(); ++i) {
        TFEL_TESTS_CHECK(std::abs(local_values[i] - values[first + i]) < 1e-9);
      }
    };
    TFEL_TESTS_CHECK(r.du.Size() == dofs[1] - dofs[0]);
    TFEL_TESTS_CHECK(r.rt.Size() == local_w_t.Size());
    TFEL_TESTS_CHECK(r.s.Size() == last_node - first_node);
    check(r.du, reference.du, dofs[0]);
    check(r.rt, reference.rt, first_node * d);
    check(r.wt, reference.wt, first_node * d);
    check(r.s, reference.s, first_node);
  }  // end of testCondensedProblem

  // all the degrees of freedom are the ones of the contact nodes: there is
  // nothing to condense
  void testUselessCondensation() {
    auto A = makeGlobalA();
    const auto first = 2 * getMPIRank(MPI_COMM_WORLD);
    auto dofs = std::array<HYPRE_BigInt, 2>{first, first + 2};
    const auto parallel_A = distribute(A, dofs);
    mfem::SparseMatrix B_t(d, 2);
    B_t.Add(0, 0, 1.0);
    B_t.Add(1, 1, 0.4);
    B_t.Finalize();
    auto ctx = Context{};
    auto r = InteriorPointContact::Result{};
    TFEL_TESTS_CHECK(!InteriorPointContactResolution::solveCondensedProblem(
        ctx, parallel_A, B_t, makeVector({0.1, -0.2}), makeVector({0.3, -0.1}),
        d, 1e-10, InteriorPointContact::Parameters{}, false, 300, r));
  }  // end of testUselessCondensation
};  // end of struct InteriorPointContactParallelTest

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactParallelTest,
                          "InteriorPointContactParallelTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactParallelTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main