/*!
 * \file   src/AlternateDelta2Acceleration.cxx
 * \brief  This file implements the `AlternateDelta2Acceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateDelta2Acceleration.hxx"

namespace mfem_mgis {

  AlternateDelta2Acceleration::AlternateDelta2Acceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 3.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the AlternateDelta2 "
            "acceleration algorithm must be an integer greater than or equal "
            "to 3");
      }
      this->ad_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the AlternateDelta2 "
            "acceleration algorithm must be strictly positive");
      }
      this->ad_epsilon = e;
    }
  }  // end of AlternateDelta2Acceleration::AlternateDelta2Acceleration

  std::string AlternateDelta2Acceleration::get_name() const {
    return "AlternateDelta2";
  }  // end of AlternateDelta2Acceleration::get_name

  void AlternateDelta2Acceleration::initialize(const int psz) {
    for (auto* v : {&this->ad_u0, &this->ad_u1, &this->ad_du0, &this->ad_du1,
                    &this->ad_d2u, &this->ad_r0, &this->ad_r1, &this->ad_dr0,
                    &this->ad_dr1, &this->ad_d2r}) {
      v->SetSize(psz);
      *v = 0.0;
    }
  }  // end of AlternateDelta2Acceleration::initialize

  void AlternateDelta2Acceleration::reset() noexcept {
  }  // end of AlternateDelta2Acceleration::reset

  void AlternateDelta2Acceleration::execute(const mfem::Vector& lambda,
                                            const mfem::Vector& lambda_new,
                                            mfem::Vector& lambda_acc,
                                            const size_type iter) {
    const auto psz = lambda.Size();
    if (this->ad_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the histories
    this->ad_u0.Swap(this->ad_u1);
    this->ad_du0.Swap(this->ad_du1);
    this->ad_dr0.Swap(this->ad_dr1);
    this->ad_r0.Swap(this->ad_r1);
    for (int i = 0; i != psz; ++i) {
      this->ad_u1[i] = lambda_new[i];
      this->ad_r1[i] = lambda_new[i] - lambda[i];
      this->ad_du1[i] = this->ad_u1[i] - this->ad_u0[i];
      this->ad_d2u[i] = this->ad_du1[i] - this->ad_du0[i];
      this->ad_dr1[i] = this->ad_r1[i] - this->ad_r0[i];
      this->ad_d2r[i] = this->ad_dr1[i] - this->ad_dr0[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if (iter >= static_cast<size_type>(this->ad_trigger)) {
      // the degeneracy scale of the least-squares factor
      const auto eps =
          100 * this->ad_epsilon * std::numeric_limits<real>::epsilon();
      if (iter == 2) {
        // the alternate secant step
        auto nr2_dr = real{};
        auto dr1_r1 = real{};
        for (int i = 0; i != psz; ++i) {
          nr2_dr += this->ad_dr1[i] * this->ad_dr1[i];
          dr1_r1 += this->ad_dr1[i] * this->ad_r1[i];
        }
        if (nr2_dr > eps * eps) {
          const auto factor = dr1_r1 / nr2_dr;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->ad_du1[i];
          }
        }
      } else {
        // the second-difference projection
        auto nr2_d2r = real{};
        auto d2r_r1 = real{};
        for (int i = 0; i != psz; ++i) {
          nr2_d2r += this->ad_d2r[i] * this->ad_d2r[i];
          d2r_r1 += this->ad_d2r[i] * this->ad_r1[i];
        }
        if (nr2_d2r > eps * eps) {
          const auto factor = d2r_r1 / nr2_d2r;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->ad_d2u[i];
          }
        }
      }
    }
  }  // end of AlternateDelta2Acceleration::execute

  AlternateDelta2Acceleration::~AlternateDelta2Acceleration() = default;

}  // end of namespace mfem_mgis