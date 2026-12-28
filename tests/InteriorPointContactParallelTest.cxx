/*!
 * \file   tests/InteriorPointContactParallelTest.cxx
 * \brief  Tests of the parallel extended route of the contact-friction
 * SOCCP resolution (issue #599, stage 2, ipm-soccp-spec.md section 10.1):
 * on two processes, the parallel coupled system (interleaved ordering and
 * column map) assembled from the processor-local data must drive the
 * Mehrotra iteration to the same solution as the sequential extended route
 * on the global problem
 * \author Thomas Helfer
 * \date   28/12/2026
 */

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