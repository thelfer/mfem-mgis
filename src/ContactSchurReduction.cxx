/*!
 * \file   src/ContactSchurReduction.cxx
 * \brief  This file implements the `ContactSchurReduction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <tuple>
#include <mfem/linalg/operator.hpp>
#include "MFEMMGIS/Constraints/ContactSchurReduction.hxx"

namespace mfem_mgis {

  ContactSchurReduction::Result ContactSchurReduction::reduce(
      Context& ctx,
      mfem::Solver& ls,
      const mfem::SparseMatrix& A,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& res,
      const mfem::Vector& w_t) {
    Result result;
    const auto N = A.Height();
    const auto nd = B_t.Height();
    if ((N <= 0) || (nd <= 0) || (A.Width() != N) || (B_t.Width() != N) ||
        (res.Size() != N) || (w_t.Size() != nd)) {
      std::ignore = ctx.registerErrorMessage(
          "ContactSchurReduction::reduce: the sizes of A, B_t, res and w_t "
          "are inconsistent");
      result.failure = "invalid problem";
      return result;
    }
    // the condensation runs the linear solver: a failure of the factorization
    // or of the solves is reported as the "solve failed" failure of the
    // documented contract, rather than propagating out of this function
    try {
      // the structural tangent is factorized once and reused for every
      // right-hand side: the rows of B_t are the columns of B_t^T
      ls.SetOperator(A);
      result.W.SetSize(nd, nd);
      result.q.SetSize(nd);
      mfem::Vector rhs(N), sol(N), col(nd);
      // W = B_t A^-1 B_t^T: the j-th column is B_t x_j, x_j = A^-1 B_t[j,:]^T
      for (int j = 0; j < nd; ++j) {
        rhs = 0.0;
        const auto* const cols = B_t.GetRowColumns(j);
        const auto* const vals = B_t.GetRowEntries(j);
        for (int e = 0; e < B_t.RowSize(j); ++e) {
          rhs[cols[e]] += vals[e];
        }
        ls.Mult(rhs, sol);
        B_t.Mult(sol, col);
        for (int i = 0; i < nd; ++i) {
          result.W(i, j) = col[i];
        }
      }
      // q = w_t - B_t A^-1 res
      ls.Mult(res, sol);
      B_t.Mult(sol, col);
      result.q = w_t;
      result.q -= col;
      return result;
    } catch (...) {
      result.failure = "solve failed";
      return result;
    }
  }  // end of ContactSchurReduction::reduce

}  // namespace mfem_mgis
