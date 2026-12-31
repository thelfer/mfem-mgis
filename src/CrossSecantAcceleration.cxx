/*!
 * \file   src/CrossSecantAcceleration.cxx
 * \brief  This file implements the `CrossSecantAcceleration` class.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <limits>
#include <string>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossSecantAcceleration.hxx"

namespace mfem_mgis {

  CrossSecantAcceleration::CrossSecantAcceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 2.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the CrossSecant acceleration "
            "algorithm must be an integer greater than or equal to 2");
      }
      this->csat = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the CrossSecant acceleration "
            "algorithm must be strictly positive");
      }
      this->cs_epsilon = e;
    }
  }  // end of CrossSecantAcceleration::CrossSecantAcceleration

  std::string CrossSecantAcceleration::get_name() const {
    return "CrossSecant";
  }  // end of CrossSecantAcceleration::get_name

  void CrossSecantAcceleration::initialize(const int psz) {
    this->csa_u0.SetSize(psz);
    this->csa_u0 = 0.0;
    this->csa_u1.SetSize(psz);
    this->csa_u1 = 0.0;
    this->csa_du.SetSize(psz);
    this->csa_du = 0.0;
    this->csa_r0.SetSize(psz);
    this->csa_r0 = 0.0;
    this->csa_r1.SetSize(psz);
    this->csa_r1 = 0.0;
    this->csa_dr.SetSize(psz);
    this->csa_dr = 0.0;
  }  // end of CrossSecantAcceleration::initialize

  void CrossSecantAcceleration::reset() noexcept {
  }  // end of CrossSecantAcceleration::reset

  void CrossSecantAcceleration::execute(const mfem::Vector& lambda,
                                        const mfem::Vector& lambda_new,
                                        mfem::Vector& lambda_acc,
                                        const size_type iter) {
    const auto psz = lambda.Size();
    if (this->csa_u1.Size() != psz) {
      this->initialize(psz);
    }
    // the residual is the current reaction minus the lagged reaction, i.e.
    // the fixed-point residual up to the sign convention of the stored
    // history: r1 = lambda_new - lambda
    this->csa_u0.Swap(this->csa_u1);
    this->csa_r0.Swap(this->csa_r1);
    for (int i = 0; i != psz; ++i) {
      this->csa_u1[i] = lambda_new[i];
      this->csa_r1[i] = lambda_new[i] - lambda[i];
      this->csa_du[i] = this->csa_u1[i] - this->csa_u0[i];
      this->csa_dr[i] = this->csa_r1[i] - this->csa_r0[i];
    }
    // the accelerated reaction is the current reaction by default
    lambda_acc = lambda_new;
    if (iter >= this->csat) {
      auto nr2_dr = real{};
      auto du_dr = real{};
      for (int i = 0; i != psz; ++i) {
        nr2_dr += this->csa_dr[i] * this->csa_dr[i];
        du_dr += this->csa_du[i] * this->csa_dr[i];
      }
      // the acceleration is skipped when the residual difference is
      // degenerate: the factor would be affected by the round-off
      const auto csa_eps =
          real{100} * this->cs_epsilon * std::numeric_limits<real>::epsilon();
      if (nr2_dr > csa_eps * csa_eps) {
        const auto factor = du_dr / nr2_dr;
        for (int i = 0; i != psz; ++i) {
          lambda_acc[i] -= factor * this->csa_r1[i];
        }
      }
    }
  }  // end of CrossSecantAcceleration::execute

  CrossSecantAcceleration::~CrossSecantAcceleration() = default;

}  // end of namespace mfem_mgis