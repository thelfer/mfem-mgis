/*!
 * \file   src/AlternateSecantAcceleration.cxx
 * \brief  This file implements the `AlternateSecantAcceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateSecantAcceleration.hxx"

namespace mfem_mgis {

  AlternateSecantAcceleration::AlternateSecantAcceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 2.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the AlternateSecant "
            "acceleration algorithm must be an integer greater than or equal "
            "to 2");
      }
      this->as_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the AlternateSecant "
            "acceleration algorithm must be strictly positive");
      }
      this->as_epsilon = e;
    }
  }  // end of AlternateSecantAcceleration::AlternateSecantAcceleration

  std::string AlternateSecantAcceleration::get_name() const {
    return "AlternateSecant";
  }  // end of AlternateSecantAcceleration::get_name

  void AlternateSecantAcceleration::initialize(const int psz) {
    this->as_u0.SetSize(psz);
    this->as_u0 = 0.0;
    this->as_u1.SetSize(psz);
    this->as_u1 = 0.0;
    this->as_r0.SetSize(psz);
    this->as_r0 = 0.0;
    this->as_r1.SetSize(psz);
    this->as_r1 = 0.0;
  }  // end of AlternateSecantAcceleration::initialize

  void AlternateSecantAcceleration::reset() noexcept {
  }  // end of AlternateSecantAcceleration::reset

  void AlternateSecantAcceleration::execute(const mfem::Vector& lambda,
                                            const mfem::Vector& lambda_new,
                                            mfem::Vector& lambda_acc,
                                            const size_type iter) {
    const auto psz = lambda.Size();
    if (this->as_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the iterate and residual histories
    this->as_u0.Swap(this->as_u1);
    this->as_r0.Swap(this->as_r1);
    auto nr2_dr = real{};
    auto dr_r1 = real{};
    for (int i = 0; i != psz; ++i) {
      this->as_u1[i] = lambda_new[i];
      this->as_r1[i] = lambda_new[i] - lambda[i];
      const auto dr = this->as_r1[i] - this->as_r0[i];
      nr2_dr += dr * dr;
      dr_r1 += dr * this->as_r1[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if (iter >= static_cast<size_type>(this->as_trigger)) {
      // the degeneracy scale of the least-squares factor
      const auto eps =
          100 * this->as_epsilon * std::numeric_limits<real>::epsilon();
      if (nr2_dr > eps * eps) {
        const auto factor = dr_r1 / nr2_dr;
        for (int i = 0; i != psz; ++i) {
          lambda_acc[i] -= factor * (this->as_u1[i] - this->as_u0[i]);
        }
      }
    }
  }  // end of AlternateSecantAcceleration::execute

  AlternateSecantAcceleration::~AlternateSecantAcceleration() = default;

}  // end of namespace mfem_mgis