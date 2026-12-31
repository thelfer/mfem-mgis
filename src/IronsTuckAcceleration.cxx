/*!
 * \file   src/IronsTuckAcceleration.cxx
 * \brief  This file implements the `IronsTuckAcceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/IronsTuckAcceleration.hxx"

namespace mfem_mgis {

  IronsTuckAcceleration::IronsTuckAcceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 2.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the IronsTuck acceleration "
            "algorithm must be an integer greater than or equal to 2");
      }
      this->it_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the IronsTuck acceleration "
            "algorithm must be strictly positive");
      }
      this->it_epsilon = e;
    }
  }  // end of IronsTuckAcceleration::IronsTuckAcceleration

  std::string IronsTuckAcceleration::get_name() const {
    return "IronsTuck";
  }  // end of IronsTuckAcceleration::get_name

  void IronsTuckAcceleration::initialize(const int psz) {
    this->it_r0.SetSize(psz);
    this->it_r0 = 0.0;
    this->it_r1.SetSize(psz);
    this->it_r1 = 0.0;
  }  // end of IronsTuckAcceleration::initialize

  void IronsTuckAcceleration::reset() noexcept {
  }  // end of IronsTuckAcceleration::reset

  void IronsTuckAcceleration::execute(const mfem::Vector& lambda,
                                      const mfem::Vector& lambda_new,
                                      mfem::Vector& lambda_acc,
                                      const size_type iter) {
    const auto psz = lambda.Size();
    if (this->it_r1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the residual history
    this->it_r0.Swap(this->it_r1);
    for (int i = 0; i != psz; ++i) {
      this->it_r1[i] = lambda_new[i] - lambda[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if ((iter >= static_cast<size_type>(this->it_trigger)) &&
        ((static_cast<int>(iter) - this->it_trigger) % 2 == 0)) {
      auto nr2_dr = real{};
      auto r1_dr = real{};
      for (int i = 0; i != psz; ++i) {
        const auto dr = this->it_r1[i] - this->it_r0[i];
        nr2_dr += dr * dr;
        r1_dr += this->it_r1[i] * dr;
      }
      // the degeneracy scale of the least-squares factor
      const auto eps =
          100 * this->it_epsilon * std::numeric_limits<real>::epsilon();
      if (nr2_dr > eps * eps) {
        const auto factor = r1_dr / nr2_dr;
        for (int i = 0; i != psz; ++i) {
          lambda_acc[i] -= factor * this->it_r1[i];
        }
      }
    }
  }  // end of IronsTuckAcceleration::execute

  IronsTuckAcceleration::~IronsTuckAcceleration() = default;

}  // end of namespace mfem_mgis