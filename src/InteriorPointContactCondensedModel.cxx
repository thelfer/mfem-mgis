/*!
 * \file   src/InteriorPointContactCondensedModel.cxx
 * \brief  This file implements the condensation of the structure on the contact
 * nodes and the associated model of the interior point iterations
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Constraints/InteriorPointContactCondensedModel.hxx"

#if defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE)

#include <algorithm>
#include <cmath>
#include <numeric>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"

// functions of LAPACK, which is required by MUMPS
extern "C" {
void dgetrf_(const int*, const int*, double*, const int*, int*, int*);
void dgetrs_(const char*,
             const int*,
             const int*,
             const double*,
             const int*,
             const int*,
             double*,
             const int*,
             int*);
}

namespace mfem_mgis {

  /*!
   * \brief solve `x (.) y = b`, where `(.)` is the Jordan product
   * \param[in] x: vector in the interior of the cone
   * \param[in] b: right hand side
   * \param[out] y: solution
   * \param[in] d: dimension of the cone
   */
  static void divideByConeVector(const real* const x,
                                 const real* const b,
                                 real* const y,
                                 const int d) {
    const auto norm = InteriorPointContact::tangentialNorm(x, d);
    const auto product = std::inner_product(x + 1, x + d, b + 1, real{});
    y[0] = (x[0] * b[0] - product) / ((x[0] - norm) * (x[0] + norm));
    for (int k = 1; k != d; ++k) {
      y[k] = (b[k] - x[k] * y[0]) / x[0];
    }
  }  // end of divideByConeVector

  /*!
   * \return the variation of the norm of the tangential part of a kinematic
   * vector
   * \param[in] wt: kinematic vector
   * \param[in] dwt: variation of the kinematic vector
   * \param[in] d: dimension of the cone
   */
  static real computeTangentialNormVariation(const real* const wt,
                                             const real* const dwt,
                                             const int d) {
    const auto norm = InteriorPointContact::tangentialNorm(wt, d);
    return norm > 0 ? std::inner_product(wt + 1, wt + d, dwt + 1, real{}) / norm
                    : real{};
  }  // end of computeTangentialNormVariation

  InteriorPointContactCondensation::InteriorPointContactCondensation(
      const mfem::HypreParMatrix& A, const std::vector<int>& contact_dofs)
      : comm(A.GetComm()), number_of_local_rows(A.NumRows()) {
    const auto first_row = static_cast<int>(A.GetRowStarts()[0]);
    auto local_dofs = contact_dofs;
    for (auto& dof : local_dofs) {
      dof += first_row + 1;
    }
    this->dofs = gatherOnFirstProcess(this->comm, local_dofs);
    auto n = static_cast<int>(this->dofs.size());
    MPI_Bcast(&n, 1, MPI_INT, 0, this->comm);
    this->data.par = 1;
    this->data.sym = 0;
    this->data.comm_fortran = static_cast<MUMPS_INT>(MPI_Comm_c2f(this->comm));
    this->run(-1);
    if ((n == 0) || (n == A.GetGlobalNumRows())) {
      return;
    }
    // no output, matrix distributed over the processes, dense Schur complement
    // on the first process
    auto* const options = this->data.icntl - 1;
    options[1] = options[2] = options[3] = -1;
    options[4] = 0;
    options[18] = 3;
    options[19] = 1;
    // terms of the rows owned by this process, numbered from one
    auto row_indices = std::vector<MUMPS_INT>{};
    auto column_indices = std::vector<MUMPS_INT>{};
    auto terms = std::vector<double>{};
    A.HostRead();
    hypre_ParCSRMatrix* const matrix = A;
    const auto add_terms = [&](hypre_CSRMatrix* const block,
                               const auto& get_column) {
      for (int i = 0; i != this->number_of_local_rows; ++i) {
        for (auto k = block->i[i]; k != block->i[i + 1]; ++k) {
          row_indices.push_back(first_row + i + 1);
          column_indices.push_back(
              static_cast<MUMPS_INT>(get_column(block->j[k])) + 1);
          terms.push_back(block->data[k]);
        }
      }
    };
    add_terms(hypre_ParCSRMatrixDiag(matrix),
              [&](const auto j) { return j + A.GetColStarts()[0]; });
    add_terms(hypre_ParCSRMatrixOffd(matrix), [&](const auto j) {
      return hypre_ParCSRMatrixColMapOffd(matrix)[j];
    });
    this->data.n = static_cast<MUMPS_INT>(A.GetGlobalNumRows());
    this->data.nnz_loc = static_cast<MUMPS_INT8>(terms.size());
    this->data.irn_loc = row_indices.data();
    this->data.jcn_loc = column_indices.data();
    this->data.a_loc = terms.data();
    this->data.size_schur = n;
    this->data.listvar_schur = this->dofs.data();
    this->run(1);
    // number of operations of an iteration, which factorizes the Schur
    // complement on the first process. Without condensation, the processes
    // would share the factorization of the tangent and the other operations on
    // its terms, whose cost has been measured
    constexpr auto operations_by_term = real{6000};
    const auto dense_operations = 2 * std::pow(real(n), 3) / 3;
    const auto sparse_operations =
        (this->data.rinfog[0] + operations_by_term * real(A.NNZ())) /
        getMPISize(this->comm);
    if ((this->data.infog[0] < 0) || (dense_operations > sparse_operations)) {
      return;
    }
    if (getMPIRank(this->comm) == 0) {
      this->schur_complement.SetSize(n);
      this->contact_values.resize(n);
      this->values.resize(this->data.n);
      this->data.schur = this->schur_complement.GetData();
    }
    // the work space, whose increase is a percentage, may be too small
    constexpr auto maximum_increase = MUMPS_INT{1000};
    for (options[14] = 40; options[14] < maximum_increase; options[14] *= 2) {
      this->run(2);
      if ((this->data.infog[0] != -8) && (this->data.infog[0] != -9)) {
        break;
      }
    }
    this->valid = this->data.infog[0] >= 0;
    // `MUMPS` stores the Schur complement by rows
    this->schur_complement.Transpose();
    this->data.nrhs = 1;
    this->data.rhs = this->values.data();
    this->data.lrhs = this->data.n;
    this->data.redrhs = this->contact_values.data();
    this->data.lredrhs = n;
  }  // end of InteriorPointContactCondensation

  void InteriorPointContactCondensation::run(const int job) {
    this->data.job = job;
    dmumps_c(&(this->data));
  }  // end of run

  bool InteriorPointContactCondensation::isValid() const noexcept {
    return this->valid;
  }  // end of isValid

  const mfem::DenseMatrix&
  InteriorPointContactCondensation::getSchurComplement() const noexcept {
    return this->schur_complement;
  }  // end of getSchurComplement

  mfem::Vector InteriorPointContactCondensation::condense(
      const mfem::Vector& b) {
    const auto rhs = gatherOnFirstProcess(
        this->comm, std::vector<double>(b.begin(), b.end()));
    std::copy(rhs.begin(), rhs.end(), this->values.begin());
    this->data.icntl[25] = 1;
    this->run(3);
    this->valid = this->valid && (this->data.infog[0] >= 0);
    auto r = mfem::Vector(static_cast<int>(this->contact_values.size()));
    std::copy(this->contact_values.begin(), this->contact_values.end(),
              r.begin());
    return r;
  }  // end of condense

  mfem::Vector InteriorPointContactCondensation::expand(const mfem::Vector& u) {
    std::copy_n(u.begin(), this->contact_values.size(),
                this->contact_values.begin());
    this->data.icntl[25] = 2;
    this->run(3);
    this->valid = this->valid && (this->data.infog[0] >= 0);
    auto x = mfem::Vector(this->number_of_local_rows);
    scatterFromFirstProcess(this->comm, this->values.data(), x.GetData(),
                            x.Size());
    return x;
  }  // end of expand

  InteriorPointContactCondensation::~InteriorPointContactCondensation() {
    this->run(-2);
  }  // end of ~InteriorPointContactCondensation

  InteriorPointContactCondensedModel::InteriorPointContactCondensedModel(
      const mfem::DenseMatrix& complement,
      const mfem::SparseMatrix& contact_rows,
      const mfem::Vector& residual,
      const mfem::Vector& kinematic_term,
      const int number_of_nodes,
      const int cone_dimension)
      : InteriorPointContactExtendedModel(
            static_cast<const mfem::Operator&>(complement),
            contact_rows,
            residual,
            kinematic_term,
            number_of_nodes,
            cone_dimension),
        S(complement),
        pivots(complement.Height()) {
  }  // end of InteriorPointContactCondensedModel

  bool InteriorPointContactCondensedModel::factorize(
      const mfem::Vector& state) const {
    const auto* const rt = state.GetData() + this->S.Height();
    const auto* const wt = rt + this->n * this->d;
    this->factors = this->S;
    // stiffness of each contact node
    auto direction = std::vector<real>(this->d);
    auto product = std::vector<real>(this->d);
    auto k = std::vector<real>(this->d);
    for (int i = 0; i != this->n; ++i) {
      const auto row = i * this->d;
      for (int b = 0; b != this->d; ++b) {
        std::fill(direction.begin(), direction.end(), real{});
        direction[b] = 1;
        direction[0] +=
            computeTangentialNormVariation(wt + row, direction.data(), this->d);
        InteriorPointContact::jprod(rt + row, direction.data(), product.data(),
                                    this->d);
        divideByConeVector(wt + row, product.data(), k.data(), this->d);
        const auto* const columns = this->B_t.GetRowColumns(row + b);
        const auto* const values = this->B_t.GetRowEntries(row + b);
        for (int a = 0; a != this->d; ++a) {
          const auto* const rows = this->B_t.GetRowColumns(row + a);
          const auto* const row_values = this->B_t.GetRowEntries(row + a);
          for (int p = 0; p != this->B_t.RowSize(row + a); ++p) {
            for (int q = 0; q != this->B_t.RowSize(row + b); ++q) {
              this->factors(rows[p], columns[q]) +=
                  row_values[p] * k[a] * values[q];
            }
          }
        }
      }
    }
    const auto m = this->S.Height();
    auto info = int{};
    dgetrf_(&m, &m, this->factors.GetData(), &m, this->pivots.data(), &info);
    return info == 0;
  }  // end of factorize

  void InteriorPointContactCondensedModel::eliminateAndSolve(
      const mfem::Vector& state,
      const mfem::Vector& rhs,
      mfem::Vector& delta) const {
    const auto m = this->S.Height();
    const auto nd = this->n * this->d;
    const auto* const rt = state.GetData() + m;
    const auto* const wt = rt + nd;
    const auto* const kinematics = rhs.GetData() + m;
    const auto* const products = kinematics + nd;
    const auto* const norms = products + nd;
    auto du = mfem::Vector(delta.GetData(), m);
    auto drt = mfem::Vector(delta.GetData() + m, nd);
    auto dwt = mfem::Vector(delta.GetData() + m + nd, nd);
    auto* const ds = delta.GetData() + m + 2 * nd;
    auto work = std::vector<real>(this->d);
    // `dwt` and `ds` from the kinematic vectors `B_t du`, stored in `dwt`, and
    // `drt` from `dwt`
    const auto recover = [&] {
      for (int i = 0; i != this->n; ++i) {
        const auto row = i * this->d;
        for (int k = 0; k != this->d; ++k) {
          dwt[row + k] -= kinematics[row + k];
        }
        ds[i] = norms[i] + computeTangentialNormVariation(
                               wt + row, dwt.GetData() + row, this->d);
        dwt[row] += ds[i];
        InteriorPointContact::jprod(rt + row, dwt.GetData() + row, work.data(),
                                    this->d);
        for (int k = 0; k != this->d; ++k) {
          work[k] = products[row + k] - work[k];
        }
        divideByConeVector(wt + row, work.data(), drt.GetData() + row, this->d);
      }
    };
    dwt = real{};
    recover();
    std::copy_n(rhs.GetData(), m, du.GetData());
    this->B_t.AddMultTranspose(drt, du);
    constexpr auto one = 1;
    auto info = int{};
    dgetrs_("N", &m, &one, this->factors.GetData(), &m, this->pivots.data(),
            du.GetData(), &m, &info);
    this->B_t.Mult(du, dwt);
    recover();
  }  // end of eliminateAndSolve

  void InteriorPointContactCondensedModel::subtractJacobianProduct(
      const mfem::Vector& state,
      const mfem::Vector& delta,
      mfem::Vector& r) const {
    const auto m = this->S.Height();
    const auto nd = this->n * this->d;
    const auto* const rt = state.GetData() + m;
    const auto* const wt = rt + nd;
    const auto du = mfem::Vector(delta.GetData(), m);
    const auto drt = mfem::Vector(delta.GetData() + m, nd);
    const auto dwt = mfem::Vector(delta.GetData() + m + nd, nd);
    const auto* const ds = delta.GetData() + m + 2 * nd;
    auto forces = mfem::Vector(r.GetData(), m);
    auto kinematics = mfem::Vector(r.GetData() + m, nd);
    auto* const products = r.GetData() + m + nd;
    auto* const norms = products + nd;
    this->S.AddMult(du, forces, -1);
    this->B_t.AddMultTranspose(drt, forces);
    this->B_t.AddMult(du, kinematics, -1);
    kinematics += dwt;
    auto a = std::vector<real>(this->d);
    auto b = std::vector<real>(this->d);
    for (int i = 0; i != this->n; ++i) {
      const auto row = i * this->d;
      kinematics[row] -= ds[i];
      InteriorPointContact::jprod(wt + row, drt.GetData() + row, a.data(),
                                  this->d);
      InteriorPointContact::jprod(rt + row, dwt.GetData() + row, b.data(),
                                  this->d);
      for (int k = 0; k != this->d; ++k) {
        products[row + k] -= a[k] + b[k];
      }
      norms[i] -= ds[i] - computeTangentialNormVariation(
                              wt + row, dwt.GetData() + row, this->d);
    }
  }  // end of subtractJacobianProduct

  bool InteriorPointContactCondensedModel::linearStep(
      const mfem::Vector& state,
      const mfem::Vector& rhs,
      mfem::Vector& delta) const {
    if ((!this->factorized) && (!this->factorize(state))) {
      return false;
    }
    this->factorized = true;
    this->eliminateAndSolve(state, rhs, delta);
    auto r = rhs;
    this->subtractJacobianProduct(state, delta, r);
    auto correction = mfem::Vector(delta.Size());
    this->eliminateAndSolve(state, r, correction);
    delta += correction;
    return std::all_of(delta.begin(), delta.end(),
                       [](const real v) { return std::isfinite(v); });
  }  // end of linearStep

}  // end of namespace mfem_mgis

#endif /* defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE) */
