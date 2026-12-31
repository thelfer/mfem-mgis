/*!
 * \file   src/SecantAcceleration.cxx
 * \brief  This file implements the `SecantAcceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SecantAcceleration.hxx"

namespace mfem_mgis {

  SecantAcceleration::SecantAcceleration(const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 3.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the Secant acceleration "
            "algorithm must be an integer greater than or equal to 3");
      }
      this->sa_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the Secant acceleration "
            "algorithm must be strictly positive");
      }
      this->sa_epsilon = e;
    }
  }  // end of SecantAcceleration::SecantAcceleration

  std::string SecantAcceleration::get_name() const {
    return "Secant";
  }  // end of SecantAcceleration::get_name

  void SecantAcceleration::initialize(const int psz) {
    this->sa_u0.SetSize(psz);
    this->sa_u0 = 0.0;
    this->sa_u1.SetSize(psz);
    this->sa_u1 = 0.0;
    this->sa_r0.SetSize(psz);
    this->sa_r0 = 0.0;
    this->sa_r1.SetSize(psz);
    this->sa_r1 = 0.0;
  }  // end of SecantAcceleration::initialize

  void SecantAcceleration::reset() noexcept {
  }  // end of SecantAcceleration::reset

  void SecantAcceleration::execute(const mfem::Vector& lambda,
                                   const mfem::Vector& lambda_new,
                                   mfem::Vector& lambda_acc,
                                   const size_type iter) {
    const auto psz = lambda.Size();
    if (this->sa_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the iterate and residual histories
    this->sa_u0.Swap(this->sa_u1);
    this->sa_r0.Swap(this->sa_r1);
    auto nr2_dr = real{};
    auto r1_dr = real{};
    for (int i = 0; i != psz; ++i) {
      this->sa_u1[i] = lambda_new[i];
      this->sa_r1[i] = lambda_new[i] - lambda[i];
      const auto dr = this->sa_r1[i] - this->sa_r0[i];
      nr2_dr += dr * dr;
      r1_dr += this->sa_r1[i] * dr;
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if (iter >= static_cast<size_type>(this->sa_trigger)) {
      // the degeneracy scale of the least-squares factor
      const auto eps =
          100 * this->sa_epsilon * std::numeric_limits<real>::epsilon();
      if (nr2_dr > eps) {
        const auto factor = r1_dr / nr2_dr;
        for (int i = 0; i != psz; ++i) {
          lambda_acc[i] -= factor * (this->sa_u1[i] - this->sa_u0[i]);
        }
      }
    }
  }  // end of SecantAcceleration::execute

  SecantAcceleration::~SecantAcceleration() = default;

}  // end of namespace mfem_mgis