/*!
 * \file   src/Alternate2DeltaAcceleration.cxx
 * \brief  This file implements the `Alternate2DeltaAcceleration` class.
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
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/Alternate2DeltaAcceleration.hxx"

namespace mfem_mgis {

  Alternate2DeltaAcceleration::Alternate2DeltaAcceleration(
      const Parameters& model_parameters) {
    // the trigger and the degeneracy scale are optional parameters; the caller
    // validates the generic forms, the algorithm enforces its own minimum
    if (contains(model_parameters, "AccelerationTrigger")) {
      const auto t =
          get<real>(may_throw, model_parameters, "AccelerationTrigger");
      if (t < 2.0 || t != std::floor(t)) {
        mgis::raise(
            "the AccelerationTrigger parameter of the Alternate2Delta "
            "acceleration algorithm must be an integer greater than or equal "
            "to 2");
      }
      this->a2_trigger = static_cast<int>(t);
    }
    if (contains(model_parameters, "AccelerationEpsilon")) {
      const auto e =
          get<real>(may_throw, model_parameters, "AccelerationEpsilon");
      if (e <= 0.0) {
        mgis::raise(
            "the AccelerationEpsilon parameter of the Alternate2Delta "
            "acceleration algorithm must be strictly positive");
      }
      this->a2_epsilon = e;
    }
  }  // end of Alternate2DeltaAcceleration::Alternate2DeltaAcceleration

  std::string Alternate2DeltaAcceleration::get_name() const {
    return "Alternate2Delta";
  }  // end of Alternate2DeltaAcceleration::get_name

  void Alternate2DeltaAcceleration::initialize(const int psz) {
    for (auto* v : {&this->a2_u0, &this->a2_u1, &this->a2_du0, &this->a2_du1,
                    &this->a2_r0, &this->a2_r1, &this->a2_dr0, &this->a2_dr1}) {
      v->SetSize(psz);
      *v = 0.0;
    }
  }  // end of Alternate2DeltaAcceleration::initialize

  void Alternate2DeltaAcceleration::reset() noexcept {
  }  // end of Alternate2DeltaAcceleration::reset

  void Alternate2DeltaAcceleration::execute(const mfem::Vector& lambda,
                                            const mfem::Vector& lambda_new,
                                            mfem::Vector& lambda_acc,
                                            const size_type iter) {
    const auto psz = lambda.Size();
    if (this->a2_u1.Size() != psz) {
      this->initialize(psz);
    }
    // rotate the histories
    this->a2_u0.Swap(this->a2_u1);
    this->a2_r0.Swap(this->a2_r1);
    this->a2_du0.Swap(this->a2_du1);
    this->a2_dr0.Swap(this->a2_dr1);
    for (int i = 0; i != psz; ++i) {
      this->a2_u1[i] = lambda_new[i];
      this->a2_r1[i] = lambda_new[i] - lambda[i];
      this->a2_du1[i] = this->a2_u1[i] - this->a2_u0[i];
      this->a2_dr1[i] = this->a2_r1[i] - this->a2_r0[i];
    }
    // the accelerated iterate is the current iterate by default
    lambda_acc = lambda_new;
    if (iter >= static_cast<size_type>(this->a2_trigger)) {
      // the degeneracy scale of the least-squares fits
      const auto eps =
          100 * this->a2_epsilon * std::numeric_limits<real>::epsilon();
      auto nr2_dr1 = real{};
      auto dr1_r1 = real{};
      for (int i = 0; i != psz; ++i) {
        nr2_dr1 += this->a2_dr1[i] * this->a2_dr1[i];
        dr1_r1 += this->a2_dr1[i] * this->a2_r1[i];
      }
      if (iter == 2) {
        // the alternate secant step
        if (nr2_dr1 > eps * eps) {
          const auto factor = dr1_r1 / nr2_dr1;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->a2_du1[i];
          }
        }
      } else {
        // the two-dimensional least-squares fit on the two last residual
        // differences
        auto nr2_dr0 = real{};
        auto dr1_dr0 = real{};
        auto dr0_r1 = real{};
        for (int i = 0; i != psz; ++i) {
          nr2_dr0 += this->a2_dr0[i] * this->a2_dr0[i];
          dr1_dr0 += this->a2_dr1[i] * this->a2_dr0[i];
          dr0_r1 += this->a2_dr0[i] * this->a2_r1[i];
        }
        const auto det = nr2_dr1 * nr2_dr0 - dr1_dr0 * dr1_dr0;
        if ((dr1_dr0 * dr1_dr0) < 0.99 * nr2_dr1 * nr2_dr0) {
          const auto l1 = (nr2_dr0 * dr1_r1 - dr1_dr0 * dr0_r1) / det;
          const auto l2 = (nr2_dr1 * dr0_r1 - dr1_dr0 * dr1_r1) / det;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= l1 * this->a2_du1[i] + l2 * this->a2_du0[i];
          }
        } else if (nr2_dr1 > eps * eps) {
          // the residual differences are nearly collinear: the alternate
          // secant step
          const auto factor = dr1_r1 / nr2_dr1;
          for (int i = 0; i != psz; ++i) {
            lambda_acc[i] -= factor * this->a2_du1[i];
          }
        }
      }
    }
  }  // end of Alternate2DeltaAcceleration::execute

  Alternate2DeltaAcceleration::~Alternate2DeltaAcceleration() = default;

}  // end of namespace mfem_mgis