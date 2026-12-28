/*!
 * \file   src/InteriorPointContactANM.cxx
 * \brief  This file implements the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation of the interior
 * point path following (issue #599, phase 3)
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include <cmath>
#include "MFEMMGIS/Constraints/InteriorPointContactANM.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"

namespace mfem_mgis {

  void InteriorPointContactANMSystem::linearPart(const mfem::Vector& x,
                                                 mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the equilibrium block: A du - B_t^T rt + res
    mfem::Vector du(x.GetData(), m);
    mfem::Vector rt(x.GetData() + m, nd);
    mfem::Vector t1(m), t2(m);
    A.Mult(du, t1);
    B_t.MultTranspose(rt, t2);
    for (std::size_t i = 0; i != m; ++i) {
      out[i] = t1[i] - t2[i] + res[i];
    }
    // the kinematic block: B_t du + w_t + E s - wt
    mfem::Vector t3(nd);
    B_t.Mult(du, t3);
    for (std::size_t i = 0; i != nd; ++i) {
      out[m + i] = t3[i] + w_t[i] - x[m + nd + i];
    }
    // the injection of s in the normal components of the kinematic block
    for (int i = 0; i != n; ++i) {
      out[m + static_cast<std::size_t>(i) * d] += x[m + 2 * nd + i];
    }
    // the Jordan and Hadamard blocks are bilinear: they vanish here
  }  // end of linearPart

  void InteriorPointContactANMSystem::bilinearPart(const mfem::Vector& x,
                                                   const mfem::Vector& xtilde,
                                                   mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the Jordan block: wt ∘ rttilde, per node
    for (int i = 0; i != n; ++i) {
      InteriorPointContact::jprod(x.GetData() + m + nd + static_cast<std::size_t>(i) * d,
                                  xtilde.GetData() + m + static_cast<std::size_t>(i) * d,
                                  out.GetData() + m + nd + static_cast<std::size_t>(i) * d,
                                  d);
    }
    // the Hadamard block: s . stilde - ell(wt) . ell(wttilde), per node: the
    // non-smooth equation is cast as a difference of Hadamard products so
    // that the series expansion is smooth at zero slip
    for (int i = 0; i != n; ++i) {
      const real l_x = InteriorPointContact::tangentialNorm(
          x.GetData() + m + nd + static_cast<std::size_t>(i) * d, d);
      const real l_xt = InteriorPointContact::tangentialNorm(
          xtilde.GetData() + m + nd + static_cast<std::size_t>(i) * d, d);
      out[m + 2 * nd + i] =
          x[m + 2 * nd + i] * xtilde[m + 2 * nd + i] - l_x * l_xt;
    }
  }  // end of bilinearPart

  void InteriorPointContactANMSystem::barrierVector(mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the unit of the Jordan algebra in the Jordan block of each node: the
    // barrier parameter enters the complementarity as tau e
    for (int i = 0; i != n; ++i) {
      out[m + nd + static_cast<std::size_t>(i) * d] = 1.0;
    }
  }  // end of barrierVector

  void InteriorPointContactANMSystem::residual(const mfem::Vector& x,
                                               const real tau,
                                               mfem::Vector& out) const {
    linearPart(x, out);
    const std::size_t sz = out.Size();
    mfem::Vector q(sz);
    bilinearPart(x, x, q);
    for (std::size_t i = 0; i != sz; ++i) {
      out[i] += q[i];
    }
    mfem::Vector F(sz);
    barrierVector(F);
    for (std::size_t i = 0; i != sz; ++i) {
      out[i] -= tau * F[i];
    }
  }  // end of residual

  void InteriorPointContactANMSystem::jacobianApply(const mfem::Vector& x,
                                                    const mfem::Vector& delta,
                                                    mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the equilibrium block: A delta_du - B_t^T delta_rt
    mfem::Vector ddu(delta.GetData(), m);
    mfem::Vector drt(delta.GetData() + m, nd);
    mfem::Vector t1(m), t2(m);
    A.Mult(ddu, t1);
    B_t.MultTranspose(drt, t2);
    for (std::size_t i = 0; i != m; ++i) {
      out[i] = t1[i] - t2[i];
    }
    // the kinematic block: B_t delta_du - delta_wt + E delta_s
    mfem::Vector t3(nd);
    B_t.Mult(ddu, t3);
    for (std::size_t i = 0; i != nd; ++i) {
      out[m + i] = t3[i] - delta[m + nd + i];
    }
    for (int i = 0; i != n; ++i) {
      out[m + static_cast<std::size_t>(i) * d] += delta[m + 2 * nd + i];
    }
    // the Jordan block: the derivative of wt ∘ rt is Arw(rt) dwt + Arw(wt)
    // drt, and Arw(a) b = a ∘ b
    for (int i = 0; i != n; ++i) {
      mfem::Vector j1(d), j2(d);
      InteriorPointContact::jprod(x.GetData() + m + static_cast<std::size_t>(i) * d,
                                  delta.GetData() + m + nd + static_cast<std::size_t>(i) * d,
                                  j1.GetData(), d);
      InteriorPointContact::jprod(x.GetData() + m + nd + static_cast<std::size_t>(i) * d,
                                  delta.GetData() + m + static_cast<std::size_t>(i) * d,
                                  j2.GetData(), d);
      for (int k = 0; k != d; ++k) {
        out[m + nd + static_cast<std::size_t>(i) * d + k] = j1[k] + j2[k];
      }
    }
    // the Hadamard block: the derivative of s^2 - ell(wt)^2 is 2 s delta_s
    // minus twice the tangential part of wt contracted with the tangential
    // part of delta_wt: d(ell^2) = 2 (wt_T . delta_wt_T)
    for (int i = 0; i != n; ++i) {
      real dot_t = 0.0;
      for (int k = 1; k != d; ++k) {
        dot_t += x[m + nd + static_cast<std::size_t>(i) * d + k] *
                 delta[m + nd + static_cast<std::size_t>(i) * d + k];
      }
      out[m + 2 * nd + i] =
          2.0 * x[m + 2 * nd + i] * delta[m + 2 * nd + i] - 2.0 * dot_t;
    }
  }  // end of jacobianApply

}  // end of namespace mfem_mgis