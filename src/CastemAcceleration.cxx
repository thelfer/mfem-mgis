/*!
 * \file   src/CastemAcceleration.cxx
 * \brief  This file implements the `CastemAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <limits>
#include <string>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CastemAcceleration.hxx"

namespace mfem_mgis {

  CastemAcceleration::CastemAcceleration(const Parameters& model_parameters) {
    // the trigger, the period and the degeneracy scale are optional
    // parameters; the caller validates the generic forms, the algorithm
    // enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 3.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the Castem acceleration "
            "algorithm must be an integer greater than or equal to 3");
      }
      this->ca_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationPeriod")) {
      const auto p =
          get<real>(may_throw, model_parameters, "AccelerationPeriod");
      if (p < 1.0 || p != std::floor(p)) {
        mgis::raise(
            "the AccelerationPeriod parameter of the Castem acceleration "
            "algorithm must be an integer greater than or equal to 1");
      }
      this->ca_period = static_cast<int>(p);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the Castem acceleration "
            "algorithm must be strictly positive");
      }
      this->ca_epsilon = e;
    }
  }  // end of CastemAcceleration::CastemAcceleration

  std::string CastemAcceleration::get_name() const {
    return "Castem";
  }  // end of CastemAcceleration::get_name

  void CastemAcceleration::initialize(const int psz) {
    for (auto* v : {&this->ca_u0, &this->ca_u1, &this->ca_u2, &this->ca_r0,
                    &this->ca_r1, &this->ca_r2, &this->ca_n0, &this->ca_n1,
                    &this->ca_tmp0, &this->ca_tmp1}) {
      v->SetSize(psz);
      *v = 0.0;
    }
  }  // end of CastemAcceleration::initialize

  void CastemAcceleration::reset() noexcept {
  }  // end of CastemAcceleration::reset

  void CastemAcceleration::execute(const mfem::Vector& lambda,
                                   const mfem::Vector& lambda_new,
                                   mfem::Vector& lambda_acc,
                                   const size_type iter) {
    const auto psz = lambda.Size();
    if (this->ca_u2.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the iterate and residual histories: the ca_2 slots are the
    // current ones, the ca_1 slots the previous ones and the ca_0 slots the
    // ones before them
    this->ca_u0.Swap(this->ca_u1);
    this->ca_u1.Swap(this->ca_u2);
    this->ca_r0.Swap(this->ca_r1);
    this->ca_r1.Swap(this->ca_r2);
    for (int i = 0; i != psz; ++i) {
      this->ca_u2[i] = lambda_new[i];
      this->ca_r2[i] = lambda_new[i] - lambda[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if ((iter >= static_cast<size_type>(this->ca_trigger)) &&
        ((static_cast<int>(iter) - this->ca_trigger) % this->ca_period == 0)) {
      // the degeneracy scale of the projection
      const auto eps =
          100 * this->ca_epsilon * std::numeric_limits<real>::epsilon();
      // the two last residual differences
      for (int i = 0; i != psz; ++i) {
        this->ca_tmp0[i] = this->ca_r1[i] - this->ca_r0[i];
        this->ca_tmp1[i] = this->ca_r2[i] - this->ca_r0[i];
      }
      auto nr0 = real{};
      for (int i = 0; i != psz; ++i) {
        nr0 += this->ca_tmp0[i] * this->ca_tmp0[i];
      }
      nr0 = std::sqrt(nr0);
      if (nr0 > eps) {
        // Gram-Schmidt orthogonalization of the two residual differences
        for (int i = 0; i != psz; ++i) {
          this->ca_n0[i] = this->ca_tmp0[i] / nr0;
        }
        auto ntmp1 = real{};
        for (int i = 0; i != psz; ++i) {
          ntmp1 += this->ca_tmp1[i] * this->ca_n0[i];
        }
        for (int i = 0; i != psz; ++i) {
          this->ca_tmp1[i] -= ntmp1 * this->ca_n0[i];
        }
        auto nr1 = real{};
        for (int i = 0; i != psz; ++i) {
          nr1 += this->ca_tmp1[i] * this->ca_tmp1[i];
        }
        nr1 = std::sqrt(nr1);
        if (nr1 > 0.1 * std::abs(ntmp1)) {
          for (int i = 0; i != psz; ++i) {
            this->ca_n1[i] = this->ca_tmp1[i] / nr1;
          }
          // the coefficients of the combination cancelling the projection of
          // the previous residual on the two orthogonalized differences
          auto p0 = real{};
          auto p1 = real{};
          for (int i = 0; i != psz; ++i) {
            p0 += this->ca_r0[i] * this->ca_n0[i];
            p1 += this->ca_r0[i] * this->ca_n1[i];
          }
          const auto c2 = -p1 / nr1;
          const auto c1 = (-p0 - ntmp1 * c2) / nr0;
          // the same linear relation is applied to the iterates
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] = (1.0 - c2 - c1) * this->ca_u0[i] +
                            c1 * this->ca_u1[i] + c2 * this->ca_u2[i];
          }
        } else {
          // the previous iterations were (almost) collinear: the combination
          // degenerates to the two last iterates
          auto p0 = real{};
          for (int i = 0; i != psz; ++i) {
            p0 += this->ca_r0[i] * this->ca_n0[i];
          }
          const auto c0 = -p0 / nr0;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] =
                (1.0 - c0) * this->ca_u0[i] + c0 * this->ca_u1[i];
          }
        }
      }
    }
  }  // end of CastemAcceleration::execute

  CastemAcceleration::~CastemAcceleration() = default;

}  // end of namespace mfem_mgis