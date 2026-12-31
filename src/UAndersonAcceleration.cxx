/*!
 * \file   src/UAndersonAcceleration.cxx
 * \brief  This file implements the `UAndersonAcceleration` class.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/UAndersonAcceleration.hxx"

namespace mfem_mgis {
  namespace {

    //! \brief packed lower-triangular covariance matrix of the Anderson
    //! updates, with the Gram-Schmidt factorisation yielding the Anderson
    //! weights. Ported from the TFEL Math covariance matrix (Castelier)
    struct CovarianceMatrix {
      using size_type = int;
      //! \brief maximal matrix size
      size_type Nmax = 0;
      //! \brief current depth of the acceleration
      size_type N = 0;
      //! \brief covariances (packed lower triangle)
      std::vector<long double> C;
      //! \brief Gram-Schmidt factors
      std::vector<long double> a;
      //! \brief norms of the orthogonalised updates
      std::vector<long double> ne;
      //! \brief resize the matrix
      void resize(size_type n) {
        this->Nmax = n;
        if (this->Nmax) {
          const auto s = static_cast<std::size_t>(this->Nmax);
          this->C.resize((s * (s + 1)) / 2);
          this->a.resize((s * (s - 1)) / 2);
          this->ne.resize(this->Nmax);
        }
      }
      //! \brief address of the start of the i-th packed row, setting the depth
      long double* get_line(size_type i) {
        if (i >= this->Nmax) {
          throw std::runtime_error(
              "CovarianceMatrix::get_line: line index exceeds the size");
        }
        if (i > this->N) {
          throw std::runtime_error(
              "CovarianceMatrix::get_line: missing lines");
        }
        this->N = i + 1;
        return this->C.data() + (i * (i + 1)) / 2;
      }
      //! \brief shift the covariances (ring buffer rotation)
      void shift() {
        auto Cij = this->C.begin();
        for (size_type i = 1; i < this->N; ++i) {
          for (size_type j = 0; j < i; ++j, ++Cij) {
            *Cij = Cij[i + 1];
          }
        }
      }
      //! \brief Gram-Schmidt factorisation, descendent order
      void GSFactorD() {
        auto ai = this->a.begin();
        auto Di = this->C.begin() + ((this->N + 2) * (this->N - 1)) / 2;
        auto Dii = Di;
        for (size_type i = 0; i < this->N; ++i) {
          // ratio e_i.x_j / e_j.e_j
          auto aij = ai;
          auto Dij = Di - i;
          for (size_type j = 0; j < i; ++j, Dij -= this->N - j) {
            if (this->ne[j] > 0) {
              aij[j] = *Dij;
              auto Dik = Di - i;
              auto ajk = this->a.begin() + (j * (j - 1)) / 2;
              for (size_type k = 0; k < j; ++k, Dik -= this->N - k) {
                aij[j] -= ajk[k] * (*Dik);
              }
              aij[j] /= this->ne[j];
            } else {
              aij[j] = 0;
            }
          }
          // alpha(ji) coefficients
          aij = ai;
          for (size_type j = 0; j < i; ++j) {
            auto akj = this->a.begin() + ((j + 3) * j) / 2;
            for (size_type k = j + 1; k < i; akj += k, ++k) {
              aij[j] -= ai[k] * (*akj);
            }
          }
          // norms
          this->ne[i] = *Dii;
          aij = ai;
          Dij = Di - i;
          for (size_type j = 0; j < i; ++j, Dij -= this->N - j) {
            this->ne[i] -= aij[j] * (*Dij);
          }
          // degeneracy safeguard
          constexpr const long double eps =
              100 * std::numeric_limits<long double>::epsilon();
          if (this->ne[i] < this->C[0] * eps * eps) {
            this->ne[i] = 0;
          }
          if (i + 1 != this->N) {
            ai += i;
            Dii -= this->N - i;
          }
        }
      }
      //! \brief Anderson weights by the Gram-Schmidt process, descendent order
      void weightsGSchmidtD(std::vector<long double>& w) {
        this->GSFactorD();
        auto rw = w.rbegin() + (this->Nmax - this->N);
        if (!(this->ne[0] > 0)) {
          // the last update is negligible: the last field is kept
          for (size_type i = 0; i != this->N; ++i) {
            rw[i] = (i == 0) ? 1.0L : 0.0L;
          }
          return;
        }
        for (size_type i = 0; i != this->N; ++i) {
          if (this->ne[i] > 0) {
            rw[i] = 1;
            const auto aij = this->a.begin() + (i * (i - 1)) / 2;
            for (size_type j = 0; j < i; ++j) {
              rw[i] -= aij[j];
            }
            rw[i] /= this->ne[i];
          } else {
            rw[i] = 0;
          }
        }
        auto d = 0.0L;
        for (size_type i = 0; i != this->N; ++i) {
          if (i + 1 != this->N) {
            auto aji = this->a.begin() + ((i + 3) * i) / 2;
            for (size_type j = i + 1; j != this->N; ++j) {
              rw[i] -= *aji * rw[j];
              if (j + 1 != this->N) {
                aji += j;
              }
            }
          }
          d += rw[i];
        }
        for (size_type i = 0; i != this->N; ++i) {
          rw[i] /= d;
        }
      }
    };  // end of struct CovarianceMatrix

  }  // end of anonymous namespace

  struct UAndersonAccelerationImpl {
    //! \brief the covariance matrix of the updates
    CovarianceMatrix cM;
    //! \brief history of the iterates
    std::vector<mfem::Vector*> u;
    //! \brief history of the updates and of the mixed iterates
    std::vector<mfem::Vector*> D;
    //! \brief previous iterate slot
    mfem::Vector* uO = nullptr;
    //! \brief current iterate slot
    mfem::Vector* uN = nullptr;
    //! \brief Anderson weights
    std::vector<long double> w;
    //! \brief number of stored updates
    int n = 0;
    //! \brief alternance counter
    int alt = 0;
    //! \brief alternance order
    int alMax = 2;
    //! \brief method order
    int Nmax = 4;
    //! \brief allocate the iterate pool (once) and rotate a used history
    void alloc() {
      if (this->u.empty()) {
        this->u.resize(this->Nmax);
        this->D.resize(this->Nmax);
        for (auto i = 0; i != this->Nmax; ++i) {
          this->u[i] = new mfem::Vector();
          this->D[i] = new mfem::Vector();
        }
        this->n = 0;
      }
      if (this->n) {
        std::swap(this->u[0], this->u[this->n - 1]);
        std::swap(this->D[0], this->D[this->n - 1]);
        this->n = 0;
      }
    }
    //! \brief resize the problem (allocate the pool vectors at size psz)
    void resize(const int psz) {
      this->cM.resize(this->Nmax);
      this->w.resize(this->Nmax);
      this->alloc();
      for (auto i = 0; i != this->Nmax; ++i) {
        this->u[i]->SetSize(psz);
        *(this->u[i]) = 0.0;
        this->D[i]->SetSize(psz);
        *(this->D[i]) = 0.0;
      }
    }
    //! \brief add the new update to the covariance matrix (row n - 1)
    void reset() {
      const auto i = this->n - 1;
      auto Cij = this->cM.get_line(i);
      for (auto j = 0; j <= i; ++j, ++Cij) {
        auto s = 0.0L;
        for (auto k = 0; k < this->u[i]->Size(); ++k) {
          s += (*this->D[i])[k] * (*this->D[j])[k];
        }
        *Cij = s;
      }
    }
    //! \brief linear combination of the stored fields
    static void linear_combinaison(mfem::Vector& out,
                                   const std::vector<mfem::Vector*>& fields,
                                   const std::vector<long double>& w,
                                   const int n) {
      for (auto i = 0; i != out.Size(); ++i) {
        auto v = double{0};
        for (auto j = 0; j != n; ++j) {
          v += (*fields[j])[i] * w[j];
        }
        out[i] = v;
      }
    }  // end of linear_combinaison
    //! \brief one Anderson iteration on the old (uO) and new (uN) slots
    void newIter() {
      if (this->n < this->Nmax) {
        ++(this->n);
      }
      // the update is stored in the old slot
      *(this->uO) -= *(this->uN);
      // covariance matrix upgrade
      this->reset();
      // projection
      if (this->n < this->Nmax) {
        this->uO = this->D[this->n];
      } else {
        this->uO = this->D[0];
      }
      if ((1 < this->n) && (this->alt == this->alMax)) {
        this->cM.weightsGSchmidtD(this->w);
        linear_combinaison(*(this->uO), this->u, this->w, this->n);
        this->alt = 1;
      } else {
        *(this->uO) = *(this->uN);
        if (this->alt < this->alMax) {
          ++(this->alt);
        }
      }
      // shift
      if (this->n == this->Nmax) {
        this->cM.shift();
        this->uN = this->u[0];
        for (auto i = 0; i < this->n - 1; ++i) {
          this->u[i] = this->u[i + 1];
        }
        this->u[this->n - 1] = this->uN;
        for (auto i = 0; i < this->n - 1; ++i) {
          this->D[i] = this->D[i + 1];
        }
        this->D[this->n - 1] = this->uO;
      } else {
        this->uN = this->u[this->n];
      }
    }  // end of newIter
    //! \brief restart the history (beginning of a time step)
    void restart() {
      this->alloc();
      this->uO = this->D[0];
      this->uN = this->u[0];
      this->alt = this->alMax;
    }  // end of restart
    //! \brief one outer update of the accelerated fixed-point iteration
    void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
                 mfem::Vector& lambda_acc, const int iter) {
      const auto current_psz = this->u.empty() ? -1 : this->u[0]->Size();
      if (lambda.Size() != current_psz) {
        this->resize(lambda.Size());
      }
      if (this->uO == nullptr) {
        // first use: initialize the slots (as restart would)
        this->uO = this->D[0];
        this->uN = this->u[0];
        this->alt = this->alMax;
        this->n = 0;
      }
      if (iter == 1) {
        // the fixed-point step started from the lagged reaction
        *(this->uO) = lambda;
      }
      *(this->uN) = lambda_new;
      this->newIter();
      lambda_acc = *(this->uO);
    }  // end of execute
    //! \brief destructor
    ~UAndersonAccelerationImpl() {
      for (auto f : this->u) {
        delete f;
      }
      for (auto f : this->D) {
        delete f;
      }
    }
  };  // end of struct UAndersonAccelerationImpl

  UAndersonAcceleration::UAndersonAcceleration(
      const Parameters& model_parameters)
      : core(std::make_unique<UAndersonAccelerationImpl>()) {
    // the method order and the alternance order are optional parameters of the
    // friction model; the caller (RigidBodyUnilateralContact) validates them,
    // so get<real> reads the integer values leniently (int or double)
    if (contains(model_parameters, "AndersonMethodOrder")) {
      this->core->Nmax = static_cast<int>(
          get<real>(may_throw, model_parameters, "AndersonMethodOrder"));
    }
    if (contains(model_parameters, "AndersonAlternance")) {
      this->core->alMax = static_cast<int>(
          get<real>(may_throw, model_parameters, "AndersonAlternance"));
    }
  }

  std::string UAndersonAcceleration::get_name() const {
    return "UAnderson";
  }  // end of UAndersonAcceleration::get_name

  void UAndersonAcceleration::reset() noexcept {
    this->core->restart();
  }  // end of UAndersonAcceleration::reset

  void UAndersonAcceleration::execute(const mfem::Vector& lambda,
                                      const mfem::Vector& lambda_new,
                                      mfem::Vector& lambda_acc,
                                      const size_type iter) {
    this->core->execute(lambda, lambda_new, lambda_acc, iter);
  }  // end of UAndersonAcceleration::execute

  UAndersonAcceleration::~UAndersonAcceleration() = default;

}  // end of namespace mfem_mgis