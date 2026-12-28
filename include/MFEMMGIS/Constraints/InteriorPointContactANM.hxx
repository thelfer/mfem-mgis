/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx
 * \brief  This file declares the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation of the interior
 * point path following (issue #599, phase 3): the system is cast as
 * `R(x, tau) = A x + b + Q(x, x) - tau F = 0`, the bilinear and linear
 * parts being those of the extended coupled system of the Mehrotra driver,
 * with the non-smooth equation recast as the Hadamard product
 * `s . s - ell(wt) . ell(wt) = 0` to remove the non-differentiability of
 * the norm at zero slip
 * \author Thomas Helfer
 * \date   28/12/2026
 * \see    InteriorPointContact, ipm-soccp-spec.md
 */

#ifndef LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX
#define LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX

#include <cstddef>
#include "MFEMMGIS/Config.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

namespace mfem_mgis {

  /*!
   * \brief the bilinear system of the contact-friction SOCCP for the Asymptotic
   * Numerical Method
   *
   * The state is the one of the extended coupled system of the Mehrotra
   * driver, `x = [du (m); rt (nd); wt (nd); s (n)]`, `nd = n d` the number
   * of cone entries and `d` the cone dimension. The system reads
   *
   * ```
   * R(x, tau) = A x + b + Q(x, x) - tau F = 0
   * ```
   *
   * with the rows, in the conventions of the library residual (the
   * kinematic row is the opposite of the second row of the paper):
   *
   * - equilibrium: `A_struct du - B_t^T rt + res`;
   * - kinematics: `B_t du + w_t + E s - wt`;
   * - Jordan complementarity: `wt ∘ rt` (bilinear), the barrier parameter
   *   entering as `- tau e`;
   * - non-smooth equation, Hadamard recast: `s . s - ell(wt) . ell(wt)`,
   *   equivalent to `s = ell(wt)` under the tracking of `s >= 0`.
   *
   * The linear part `A x + b` and the bilinear part `Q(x, xtilde)` are
   * exposed separately: the Taylor recurrence of the continuation solves,
   * at each order, the Jacobian system with the right-hand side built from
   * the bilinear terms of the lower orders. The Jacobian is the derivative
   * of `R` with respect to `x`: the Jordan row carries the arrow matrices
   * `Arw(wt)` and `Arw(rt)`, and the Hadamard row carries the derivative of
   * `ell(wt)^2`, which is twice the tangential part of `wt`.
   *
   * \see InteriorPointContactExtendedModel, ipm-soccp-spec.md section 10
   */
  struct InteriorPointContactANMSystem {
    /*!
     * \brief constructor
     * \param[in] A_: the free structural tangent, `m x m`
     * \param[in] B_t_: the rescaled contact rows, `nd x m`
     * \param[in] res_: the structural residual without the contact loads,
     * `m` entries, solver convention (`f_int - f_ext`)
     * \param[in] w_t_: the gap-driven kinematic term, `nd` entries
     * \param[in] n_: the number of contact nodes
     * \param[in] d_: the cone dimension
     */
    InteriorPointContactANMSystem(const mfem::SparseMatrix& A_,
                                  const mfem::SparseMatrix& B_t_,
                                  const mfem::Vector& res_,
                                  const mfem::Vector& w_t_,
                                  const int n_, const int d_)
        : A(A_), B_t(B_t_), res(res_), w_t(w_t_), n(n_), d(d_) {}
    //! \brief the free structural tangent
    const mfem::SparseMatrix& A;
    //! \brief the rescaled contact rows
    const mfem::SparseMatrix& B_t;
    //! \brief the structural residual without the contact loads
    const mfem::Vector& res;
    //! \brief the gap-driven kinematic term
    const mfem::Vector& w_t;
    //! \brief the number of contact nodes
    const int n;
    //! \brief the cone dimension
    const int d;
    /*!
     * \brief the number of entries of the state vector: `m + 2 n d + n`
     * \return the state size
     */
    [[nodiscard]] std::size_t stateSize() const noexcept {
      return A.Width() + 2 * static_cast<std::size_t>(n) * d + n;
    }
    /*!
     * \brief the linear part of the system: `A x + b`
     * \param[in] x: the state vector
     * \param[out] out: the linear part, of the state layout
     *
     * The equilibrium and kinematic rows are linear in the state; the
     * Jordan and Hadamard rows are bilinear and vanish here. The constant
     * term `b` carries the structural residual and the gap-driven term.
     */
    void linearPart(const mfem::Vector& x, mfem::Vector& out) const;
    /*!
     * \brief the bilinear part of the system: `Q(x, xtilde)`
     * \param[in] x: the first state vector
     * \param[in] xtilde: the second state vector
     * \param[out] out: the bilinear part, of the state layout
     *
     * The Jordan row reads `wt ∘ rttilde` and the Hadamard row
     * `s . stilde - ell(wt) . ell(wttilde)`: the non-smooth equation is
     * cast as a difference of Hadamard products so that the series
     * expansion of the continuation is smooth at zero slip.
     */
    void bilinearPart(const mfem::Vector& x, const mfem::Vector& xtilde,
                      mfem::Vector& out) const;
    /*!
     * \brief the barrier vector `F`: the unit of the Jordan algebra in the
     * Jordan row of each node, zero elsewhere
     * \param[out] out: the barrier vector, of the state layout
     */
    void barrierVector(mfem::Vector& out) const;
    /*!
     * \brief the residual of the system: `R(x, tau) = A x + b + Q(x, x) - tau F`
     * \param[in] x: the state vector
     * \param[in] tau: the barrier parameter
     * \param[out] out: the residual, of the state layout
     */
    void residual(const mfem::Vector& x, const real tau,
                  mfem::Vector& out) const;
    /*!
     * \brief the action of the Jacobian of the system with respect to the
     * state at `x`: `J(x) delta`
     * \param[in] x: the state vector at which the Jacobian is computed
     * \param[in] delta: the direction
     * \param[out] out: the action of the Jacobian, of the state layout
     *
     * The Jordan row carries the arrow matrices `Arw(wt)` acting on
     * `delta_rt` and `Arw(rt)` acting on `delta_wt`; the Hadamard row
     * carries the derivative of `ell(wt)^2`, which is twice the tangential
     * part of `wt`, and `2 diag(s)` acting on `delta_s`.
     */
    void jacobianApply(const mfem::Vector& x, const mfem::Vector& delta,
                       mfem::Vector& out) const;
  };  // end of struct InteriorPointContactANMSystem

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_CONSTRAINTS_INTERIORPOINTCONTACTANM_HXX */