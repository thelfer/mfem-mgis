/*!
 * \file   src/InteriorPointFriction.cxx
 * \brief  This file implements the `InteriorPointFriction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <cmath>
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
        !(p.floor > 0.0) || !(p.margin > 0.0 && p.margin < 1e-3) ||
        !(p.tolerance > 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::configure: invalid schedule parameters");
      return false;
    }
    this->n_t = n_t;
    this->p = p;
    this->radii = mfem::Vector{};
    this->T = mfem::Vector{};
    this->n_active = 0;
    this->mu_b = 0.0;
    return true;
  }  // end of InteriorPointFriction::configure

  real InteriorPointFriction::floorValue() const noexcept {
    real c_max = 0.0;
    for (int i = 0; i < this->radii.Size(); ++i) {
      c_max = std::max(c_max, this->radii[i]);
    }
    return this->p.floor * c_max * c_max;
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
    const auto n_nodes = radii.Size();
    // the resolution is configured (n_t > 0), checked above
    const std::size_t old_nodes =
        static_cast<std::size_t>(this->T.Size()) / this->n_t;
    // the friction force state is resized: the values of the nodes which
    // were active are kept, the new blocks start at the center of their
    // ball (the warm start of the schedule under a membership change)
    mfem::Vector newT(static_cast<int>(n_nodes) * static_cast<int>(this->n_t));
    newT = 0.0;
    const std::size_t keep =
        std::min(old_nodes, static_cast<std::size_t>(n_nodes)) * this->n_t;
    for (std::size_t i = 0; i < keep; ++i) {
      newT[i] = this->T[i];
    }
    this->T = newT;
    this->n_active = 0;
    for (int i = 0; i < n_nodes; ++i) {
      const real c = radii[i];
      mfem::Vector block;
      block.MakeRef(this->T, i * static_cast<int>(this->n_t),
                    static_cast<int>(this->n_t));
      if (c > 0.0) {
        // the carried-over or the accelerated states may lie outside the
        // refreshed ball: they are re-interiorized
        this->interiorize(block, c);
        ++this->n_active;
      } else {
        block = 0.0;
      }
    }
    this->radii = radii;
    return true;
  }  // end of InteriorPointFriction::setConeRadii

  bool InteriorPointFriction::startResolution(Context& ctx,
                                              const real slip_scale) {
    if (this->n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::startResolution: the resolution is not "
          "configured");
      return false;
    }
    real c_max = 0.0;
    for (int i = 0; i < this->radii.Size(); ++i) {
      c_max = std::max(c_max, this->radii[i]);
    }
    // the nodes which carry no friction: nothing to resolve
    if (c_max <= 0.0) {
      this->mu_b = 0.0;
      return true;
    }
    // the initial barrier: the largest of the three anchors
    // - the complementarity product |sigma| c (the Mehrotra gap at the
    //   start of the schedule),
    // - the scale anchor c max(1, |sigma|): in physical units c << 1, it
    //   self-conditions the start (the barrier Hessian ~ 2/c >> 1),
    // - the conditioning anchor barrier_stiffness c^2 / 2: it conditions
    //   the start when the radii are of order one (the unit-test world),
    //   the barrier Hessian at the center of the balls being
    //   theta * barrier_stiffness
    this->mu_b = this->p.theta *
                 std::max({std::abs(slip_scale) * c_max,
                           c_max * std::max(1.0, std::abs(slip_scale)),
                           this->p.barrier_stiffness * c_max * c_max / 2.0});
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

  bool InteriorPointFriction::warmStart(Context& ctx, const mfem::Vector& T) {
    if (this->n_t == 0) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::warmStart: the resolution is not "
          "configured");
      return false;
    }
    if (T.Size() != this->T.Size()) {
      ctx.registerErrorMessage(
          "InteriorPointFriction::warmStart: the guess must have the layout "
          "of the current state");
      return false;
    }
    this->T = T;
    for (int i = 0; i < this->radii.Size(); ++i) {
      const real c = this->radii[i];
      mfem::Vector block;
      block.MakeRef(this->T, i * static_cast<int>(this->n_t),
                    static_cast<int>(this->n_t));
      if (c > 0.0) {
        this->interiorize(block, c);
      } else {
        block = 0.0;
      }
    }
    return true;
  }  // end of InteriorPointFriction::warmStart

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
      if (c <= 0.0) {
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
    // friction (the initial barrier is anchored on the cone radii)
    return this->mu_b <= this->floorValue();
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