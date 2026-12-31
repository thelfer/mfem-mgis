/*!
 * \file   src/CrossedDelta2Acceleration.cxx
 * \brief  This file implements the `CrossedDelta2Acceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossedDelta2Acceleration.hxx"

namespace mfem_mgis {

  CrossedDelta2Acceleration::CrossedDelta2Acceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 3.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the CrossedDelta2 "
            "acceleration algorithm must be an integer greater than or equal "
            "to 3");
      }
      this->cd_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the CrossedDelta2 "
            "acceleration algorithm must be strictly positive");
      }
      this->cd_epsilon = e;
    }
  }  // end of CrossedDelta2Acceleration::CrossedDelta2Acceleration

  std::string CrossedDelta2Acceleration::get_name() const {
    return "CrossedDelta2";
  }  // end of CrossedDelta2Acceleration::get_name

  void CrossedDelta2Acceleration::initialize(const int psz) {
    for (auto* v : {&this->cd_u0, &this->cd_u1, &this->cd_du, &this->cd_r0,
                    &this->cd_r1, &this->cd_dr0, &this->cd_dr1, &this->cd_d2r}) {
      v->SetSize(psz);
      *v = 0.0;
    }
  }  // end of CrossedDelta2Acceleration::initialize

  void CrossedDelta2Acceleration::reset() noexcept {
  }  // end of CrossedDelta2Acceleration::reset

  void CrossedDelta2Acceleration::execute(const mfem::Vector& lambda,
                                          const mfem::Vector& lambda_new,
                                          mfem::Vector& lambda_acc,
                                          const size_type iter) {
    const auto psz = lambda.Size();
    if (this->cd_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the histories
    this->cd_u0.Swap(this->cd_u1);
    this->cd_r0.Swap(this->cd_r1);
    this->cd_dr0.Swap(this->cd_dr1);
    for (int i = 0; i != psz; ++i) {
      this->cd_u1[i] = lambda_new[i];
      this->cd_r1[i] = lambda_new[i] - lambda[i];
      this->cd_du[i] = this->cd_u1[i] - this->cd_u0[i];
      this->cd_dr1[i] = this->cd_r1[i] - this->cd_r0[i];
      this->cd_d2r[i] = this->cd_dr1[i] - this->cd_dr0[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if (iter >= static_cast<size_type>(this->cd_trigger)) {
      // the degeneracy scale of the crossed least-squares factor
      const auto eps =
          100 * this->cd_epsilon * std::numeric_limits<real>::epsilon();
      if (iter == 2) {
        // the crossed secant step
        auto nr2_dr = real{};
        auto du_dr = real{};
        for (int i = 0; i != psz; ++i) {
          nr2_dr += this->cd_dr1[i] * this->cd_dr1[i];
          du_dr += this->cd_du[i] * this->cd_dr1[i];
        }
        if (nr2_dr > eps * eps) {
          const auto factor = du_dr / nr2_dr;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->cd_r1[i];
          }
        }
      } else {
        // the crossed factor on the second residual difference
        auto nr2_d2r = real{};
        auto du_d2r = real{};
        for (int i = 0; i != psz; ++i) {
          nr2_d2r += this->cd_d2r[i] * this->cd_d2r[i];
          du_d2r += this->cd_du[i] * this->cd_d2r[i];
        }
        if (nr2_d2r > eps * eps) {
          const auto factor = du_d2r / nr2_d2r;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->cd_dr1[i];
          }
        }
      }
    }
  }  // end of CrossedDelta2Acceleration::execute

  CrossedDelta2Acceleration::~CrossedDelta2Acceleration() = default;

}  // end of namespace mfem_mgis