/*!
 * \file   src/SteffensenAcceleration.cxx
 * \brief  This file implements the `SteffensenAcceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SteffensenAcceleration.hxx"

namespace mfem_mgis {

  SteffensenAcceleration::SteffensenAcceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // (the model owning the fixed-point iteration) validates the generic
    // forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 3.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the Steffensen acceleration "
            "algorithm must be an integer greater than or equal to 3");
      }
      this->st_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the Steffensen acceleration "
            "algorithm must be strictly positive");
      }
      this->st_epsilon = e;
    }
  }  // end of SteffensenAcceleration::SteffensenAcceleration

  std::string SteffensenAcceleration::get_name() const {
    return "Steffensen";
  }  // end of SteffensenAcceleration::get_name

  void SteffensenAcceleration::initialize(const int psz) {
    this->st_u0.SetSize(psz);
    this->st_u0 = 0.0;
    this->st_u1.SetSize(psz);
    this->st_u1 = 0.0;
    this->st_u2.SetSize(psz);
    this->st_u2 = 0.0;
  }  // end of SteffensenAcceleration::initialize

  void SteffensenAcceleration::reset() noexcept {
  }  // end of SteffensenAcceleration::reset

  void SteffensenAcceleration::execute(const mfem::Vector& lambda,
                                       const mfem::Vector& lambda_new,
                                       mfem::Vector& lambda_acc,
                                       const size_type iter) {
    const auto psz = lambda.Size();
    if (this->st_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the iterate history: st_u2 is the current iterate
    this->st_u0.Swap(this->st_u1);
    this->st_u1.Swap(this->st_u2);
    for (int i = 0; i != psz; ++i) {
      this->st_u2[i] = lambda_new[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if ((iter >= static_cast<size_type>(this->st_trigger)) &&
        ((static_cast<int>(iter) - this->st_trigger) % 2 == 0)) {
      // the degeneracy scale of the componentwise Aitken extrapolation
      const auto eps =
          100 * this->st_epsilon * std::numeric_limits<real>::epsilon();
      for (int i = 0; i != psz; ++i) {
        const auto du1 = this->st_u1[i] - this->st_u0[i];
        const auto du2 = this->st_u2[i] - this->st_u1[i];
        if ((std::abs(du2) > eps) && (std::abs(du1) > eps)) {
          const auto i1 = 1.0 / du2;
          const auto i2 = 1.0 / du1;
          if (std::abs(i1 - i2) > eps) {
            // the Aitken estimate of the fixed point from the last three
            // iterates of the component
            lambda_acc[i] = this->st_u1[i] + 1.0 / (i1 - i2);
          }
        }
      }
    }
  }  // end of SteffensenAcceleration::execute

  SteffensenAcceleration::~SteffensenAcceleration() = default;

}  // end of namespace mfem_mgis