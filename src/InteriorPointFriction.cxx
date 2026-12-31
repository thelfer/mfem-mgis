/*!
 * \file   src/InteriorPointFriction.cxx
 * \brief  This file implements the `InteriorPointFriction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include "MFEMMGIS/Constraints/InteriorPointFriction.hxx"

namespace mfem_mgis {

  bool InteriorPointFriction::configure(Context& ctx, const std::size_t n_t) {
    return this->configure(ctx, n_t, Parameters{});
  }  // end of InteriorPointFriction::configure

  bool InteriorPointFriction::configure(Context& ctx,
                                        const std::size_t n_t,
                                        const Parameters& p) {
    if (n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::configure: the tangential dimension must "
          "be positive");
      return false;
    }
    if (!(p.theta > 0.0) || !(p.kappa > 0.0 && p.kappa < 1.0) ||
        !(p.floor > 0.0) || !(p.margin > 0.0 && p.margin < 1e-3)) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::configure: invalid schedule parameters");
      return false;
    }
    this->n_t = n_t;
    this->p = p;
    this->radii = mfem::Vector{};
    this->n_active = 0;
    this->mu_b = 0.0;
    this->multipliers.clear();
    return true;
  }  // end of InteriorPointFriction::configure

  real InteriorPointFriction::largestConeRadius() const noexcept {
    auto c_max = real{};
    for (const auto c : this->radii) {
      if (std::isfinite(c)) {
        c_max = std::max(c_max, c);
      }
    }
    return c_max;
  }  // end of InteriorPointFriction::largestConeRadius

  real InteriorPointFriction::floorValue() const noexcept {
    const auto c_max = this->largestConeRadius();
    return this->p.floor * c_max * c_max / this->stiffness;
  }

  void InteriorPointFriction::interiorize(mfem::Vector& block,
                                          const real c) const noexcept {
    real n2 = 0.0;
    for (std::size_t k = 0; k < this->n_t; ++k) {
      n2 += block[k] * block[k];
    }
    const real r_max = (1.0 - this->p.margin) * c;
    if (n2 > r_max * r_max && n2 > 0.0) {
      const real s = r_max / std::sqrt(n2);
      for (std::size_t k = 0; k < this->n_t; ++k) {
        block[k] *= s;
      }
    }
  }  // end of InteriorPointFriction::interiorize

  bool InteriorPointFriction::setConeRadii(Context& ctx,
                                           const mfem::Vector& radii) {
    if (this->n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::setConeRadii: the resolution is not "
          "configured");
      return false;
    }
    // the law holds no friction-force state: the forces belong to the caller
    // and are passed to the barrier evaluation as a parameter (the single-owner
    // invariant, spec 9.6). Refreshing the radii only updates the active count;
    // the caller re-interiorizes its own state against the new balls (via
    // interiorizeForces) when the membership changes
    this->n_active = 0;
    for (int i = 0; i < radii.Size(); ++i) {
      if ((radii[i] > 0.0) && (std::isfinite(radii[i]))) {
        ++this->n_active;
      }
    }
    this->radii = radii;
    return true;
  }  // end of InteriorPointFriction::setConeRadii

  bool InteriorPointFriction::startResolution(Context& ctx,
                                              const real slip_scale,
                                              const real largest_stiffness) {
    if (this->n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::startResolution: the resolution is not "
          "configured");
      return false;
    }
    if (!(largest_stiffness > 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::startResolution: the stiffness must be "
          "positive");
      return false;
    }
    this->stiffness = largest_stiffness;
    this->multipliers.clear();
    const auto c_max = this->largestConeRadius();
    // the nodes which carry no friction: nothing to resolve
    if (c_max <= 0.0) {
      this->mu_b = 0.0;
      return true;
    }
    // the initial barrier: the largest of the two anchors
    // - the complementarity product |sigma| c (the Mehrotra gap at the
    //   start of the schedule),
    // - the conditioning anchor barrier_stiffness c^2 / (2 k): the barrier
    //   Hessian at the center of the balls is `theta barrier_stiffness`
    //   times the compliance 1 / k of the nodes.
    // The barrier parameter is the product of a force and a length: an anchor
    // which is not would depend on the system of units
    this->mu_b = this->p.theta * std::max(std::abs(slip_scale) * c_max,
                                          this->p.barrier_stiffness * c_max *
                                              c_max / (2.0 * this->stiffness));
    return true;
  }  // end of InteriorPointFriction::startResolution

  bool InteriorPointFriction::advanceSchedule(Context& ctx) {
    if (this->n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::advanceSchedule: the resolution is not "
          "configured");
      return false;
    }
    const real fl = this->floorValue();
    const real next = this->p.kappa * this->mu_b;
    if (next <= fl) {
      // the path limit is reached: the caller polishes the solution at
      // the floor and stops
      this->mu_b = fl;
      return false;
    }
    this->mu_b = next;
    return true;
  }  // end of InteriorPointFriction::advanceSchedule

  void InteriorPointFriction::interiorizeForces(
      mfem::Vector& T) const noexcept {
    if (this->n_t == 0) {
      return;
    }
    const auto n_t = static_cast<int>(this->n_t);
    for (int i = 0; i < T.Size() / n_t; ++i) {
      const real c = (i < this->radii.Size()) ? this->radii[i] : 0.0;
      mfem::Vector block;
      block.MakeRef(T, i * n_t, n_t);
      if (c > 0.0) {
        this->interiorize(block, c);
      } else {
        block = 0.0;
      }
    }
  }  // end of InteriorPointFriction::interiorizeForces

  bool InteriorPointFriction::barrierResidual(
      Context& ctx,
      const mfem::Vector& T,
      const mfem::Vector& sigma,
      mfem::Vector& out) const noexcept {
    const auto n_t = static_cast<int>(this->n_t);
    const auto expected = this->radii.Size() * n_t;
    if (this->n_t == 0 || T.Size() != expected || sigma.Size() != expected ||
        out.Size() != expected) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::barrierResidual: the vectors must have the "
          "layout of the state");
      return false;
    }
    out = 0.0;
    for (int i = 0; i < this->radii.Size(); ++i) {
      const real c = this->radii[i];
      const int offset = i * n_t;
      if (c <= 0.0) {
        continue;  // the node carries no friction: the block vanishes
      }
      real t2 = 0.0;
      for (int k = 0; k < n_t; ++k) {
        t2 += T[offset + k] * T[offset + k];
      }
      const real den = c * c - t2;
      if (den <= 0.0) {
        ctx.registerErrorMessage(
            "InteriorPointFriction::barrierResidual: the friction force "
            "lies outside the ball");
        return false;
      }
      // g(T) = 2 T / (c^2 - |T|^2)
      for (int k = 0; k < n_t; ++k) {
        out[offset + k] =
            sigma[offset + k] + this->mu_b * 2.0 * T[offset + k] / den;
      }
    }
    return true;
  }  // end of InteriorPointFriction::barrierResidual

  real InteriorPointFriction::barrierError(
      const mfem::Vector& T, const mfem::Vector& sigma) const noexcept {
    const auto dimension = static_cast<int>(this->n_t);
    auto c_max = real{};
    auto error = real{};
    for (int i = 0; i < this->radii.Size(); ++i) {
      const auto c = this->radii[i];
      if ((c <= 0) || (!std::isfinite(c))) {
        continue;
      }
      c_max = std::max(c_max, c);
      auto t2 = real{};
      for (int k = 0; k != dimension; ++k) {
        t2 += T[i * dimension + k] * T[i * dimension + k];
      }
      const auto den = c * c - t2;
      if (den <= 0) {
        return std::numeric_limits<real>::max();
      }
      // the equation is |T'| + 2 k mu_b |T'| / (c^2 - |T'|^2) = |w|, T' being
      // parallel to w = T - k sigma. The left hand side increases with |T'|
      auto w = std::array<real, 2>{};
      auto w2 = real{};
      for (int k = 0; k != dimension; ++k) {
        w[k] =
            T[i * dimension + k] - this->stiffness * sigma[i * dimension + k];
        w2 += w[k] * w[k];
      }
      const auto nw = std::sqrt(w2);
      auto lower = real{};
      auto upper = c;
      for (int iteration = 0; iteration != 60; ++iteration) {
        const auto t = (lower + upper) / 2;
        const auto is_below =
            (nw - t) * (c - t) * (c + t) > 2 * this->stiffness * this->mu_b * t;
        (is_below ? lower : upper) = t;
      }
      auto n2 = real{};
      for (int k = 0; k != dimension; ++k) {
        const auto dT =
            (nw > 0 ? lower * w[k] / nw : real{}) - T[i * dimension + k];
        n2 += dT * dT;
      }
      error = std::max(error, std::sqrt(n2));
    }
    return c_max > 0 ? error / c_max : real{};
  }  // end of InteriorPointFriction::barrierError

  bool InteriorPointFriction::barrierHessian(Context& ctx,
                                             const mfem::Vector& T,
                                             mfem::SparseMatrix& out) const {
    const auto n_t = static_cast<int>(this->n_t);
    const auto expected = this->radii.Size() * n_t;
    if (this->n_t == 0 || T.Size() != expected) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::barrierHessian: the friction forces must "
          "have the layout of the state");
      return false;
    }
    for (int i = 0; i < this->radii.Size(); ++i) {
      const real c = this->radii[i];
      const int offset = i * n_t;
      if ((c <= 0.0) || (!std::isfinite(c))) {
        continue;
      }
      real t2 = 0.0;
      for (int k = 0; k < n_t; ++k) {
        t2 += T[offset + k] * T[offset + k];
      }
      const real den = c * c - t2;
      if (den <= 0.0) {
        ctx.registerErrorMessage(
            "InteriorPointFriction::barrierHessian: the friction force lies "
            "outside the ball");
        return false;
      }
      // H = 2 [(c^2 - |T|^2) I + 2 T T^T] / (c^2 - |T|^2)^2, scaled by
      // the barrier parameter
      for (int j = 0; j < n_t; ++j) {
        for (int k = 0; k < n_t; ++k) {
          const real val = this->mu_b * 2.0 *
                           ((den == 0.0 ? 0.0 : (j == k ? den : 0.0)) +
                            2.0 * T[offset + j] * T[offset + k]) /
                           (den * den);
          if (val != 0.0) {
            out.Add(offset + j, offset + k, val);
          }
        }
      }
    }
    return true;
  }  // end of InteriorPointFriction::barrierHessian

  bool InteriorPointFriction::primalDualHessian(Context& ctx,
                                                const mfem::Vector& T,
                                                mfem::SparseMatrix& out) const {
    const auto dimension = static_cast<int>(this->n_t);
    const auto n = this->radii.Size();
    if ((this->n_t == 0) || (T.Size() != n * dimension)) {
      return ctx.registerErrorMessage(
          "InteriorPointFriction::primalDualHessian: the friction forces must "
          "have the layout of the state");
    }
    this->multipliers.resize(n, real{});
    for (int i = 0; i != n; ++i) {
      const auto c = this->radii[i];
      if ((c <= 0) || (!std::isfinite(c))) {
        this->multipliers[i] = 0;
        continue;
      }
      const auto offset = i * dimension;
      auto t2 = real{};
      for (int k = 0; k != dimension; ++k) {
        t2 += T[offset + k] * T[offset + k];
      }
      const auto den = c * c - t2;
      if (den <= 0) {
        return ctx.registerErrorMessage(
            "InteriorPointFriction::primalDualHessian: the friction force lies "
            "outside the ball");
      }
      auto& z = this->multipliers[i];
      if (z <= 0) {
        z = 2 * this->mu_b / den;
      }
      for (int j = 0; j != dimension; ++j) {
        for (int k = 0; k != dimension; ++k) {
          const auto v = z * ((j == k ? real{1} : real{}) +
                              2 * T[offset + j] * T[offset + k] / den);
          if (v != real{}) {
            out.Add(offset + j, offset + k, v);
          }
        }
      }
    }
    return true;
  }  // end of InteriorPointFriction::primalDualHessian

  void InteriorPointFriction::applyPrimalDualCorrection(
      mfem::Vector& T, const mfem::Vector& dT) const noexcept {
    // fraction of the step to the boundary
    constexpr auto fraction = real{0.99};
    const auto dimension = static_cast<int>(this->n_t);
    const auto n = std::min(this->radii.Size(),
                            static_cast<int>(this->multipliers.size()));
    if ((T.Size() < n * dimension) || (dT.Size() != T.Size())) {
      return;
    }
    for (int i = 0; i != n; ++i) {
      const auto c = this->radii[i];
      if (c <= 0) {
        continue;
      }
      const auto offset = i * dimension;
      if (!std::isfinite(c)) {
        // the friction force of a sticking node is not bounded
        for (int k = 0; k != dimension; ++k) {
          T[offset + k] += dT[offset + k];
        }
        continue;
      }
      auto t2 = real{};
      auto td = real{};
      auto d2 = real{};
      for (int k = 0; k != dimension; ++k) {
        t2 += T[offset + k] * T[offset + k];
        td += T[offset + k] * dT[offset + k];
        d2 += dT[offset + k] * dT[offset + k];
      }
      const auto den = c * c - t2;
      if ((den <= 0) || (d2 <= 0)) {
        continue;
      }
      auto& z = this->multipliers[i];
      const auto dz = (2 * this->mu_b - z * den + 2 * z * td) / den;
      z += dz < 0 ? std::min(real{1}, -fraction * z / dz) * dz : dz;
      // the whole correction is applied, then the force is brought back into
      // the ball along its direction. If the step was limited by the boundary,
      // a force close to it could not turn: the length of the step would be
      // limited by the curvature of the ball. The product of the multiplier and
      // of the distance to the boundary is kept large enough with respect to
      // the barrier parameter
      constexpr auto centrality = real{0.1};
      const auto product = centrality * 2 * this->mu_b;
      const auto distance =
          std::max(std::min(product / z, c * c / 4),
                   100 * std::numeric_limits<real>::epsilon() * c * c);
      t2 += 2 * td + d2;
      const auto s = (c * c - t2 < distance)
                         ? std::sqrt((c * c - distance) / t2)
                         : real{1};
      for (int k = 0; k != dimension; ++k) {
        T[offset + k] = s * (T[offset + k] + dT[offset + k]);
      }
      t2 *= s * s;
      z = std::max(z, product / (c * c - t2));
    }
  }  // end of InteriorPointFriction::applyPrimalDualCorrection

  real InteriorPointFriction::ballStepBound(
      const mfem::Vector& T, const mfem::Vector& dT) const noexcept {
    const auto n_t = static_cast<int>(this->n_t);
    if (this->n_t == 0 || T.Size() != dT.Size() ||
        T.Size() != this->radii.Size() * n_t) {
      // a zero step is the safe answer to a layout violation
      return 0.0;
    }
    real alpha = 1.0;
    const real r2 = (1.0 - this->p.margin) * (1.0 - this->p.margin);
    for (int i = 0; i < this->radii.Size(); ++i) {
      const real c = this->radii[i];
      if (c <= 0.0) {
        continue;
      }
      const int offset = i * n_t;
      real t2 = 0.0, dd = 0.0, td = 0.0;
      for (int k = 0; k < n_t; ++k) {
        t2 += T[offset + k] * T[offset + k];
        dd += dT[offset + k] * dT[offset + k];
        td += T[offset + k] * dT[offset + k];
      }
      const real q0 = t2 - r2 * c * c;
      if (dd == 0.0) {
        if (td > 0.0) {
          alpha = std::min(alpha, std::max(0.0, -q0 / (2.0 * td)));
        }
        continue;
      }
      const real disc = td * td - dd * q0;
      if (disc >= 0.0) {
        alpha = std::min(alpha, (-td + std::sqrt(disc)) / dd);
      }
    }
    return std::max(0.0, alpha);
  }  // end of InteriorPointFriction::ballStepBound

  bool InteriorPointFriction::scheduleDone() const noexcept {
    // the schedule is done when the barrier parameter reached the path
    // limit, and when there is nothing to resolve: the barrier parameter
    // is zero before the resolution starts or when no node carries
    // friction (the initial barrier is anchored on the cone radii). The nodes
    // may also leave the contact during the resolution: the limit of the
    // barrier parameter then vanishes and would never be reached
    return (this->n_active == 0) || (this->mu_b <= this->floorValue());
  }

  bool InteriorPointFriction::setBarrierParameter(Context& ctx,
                                                  const real mu_b) {
    if (!(mu_b >= 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::setBarrierParameter: the barrier parameter "
          "must be non-negative");
      return false;
    }
    this->mu_b = mu_b;
    return true;
  }  // end of InteriorPointFriction::setBarrierParameter

}  // namespace mfem_mgis