/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContact.hxx
 * \brief  This file declares the `InteriorPointContact` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACT_HXX

#include <cstddef>
#include <string>
#include <vector>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactModel.hxx"

namespace mfem_mgis {

  /*!
   * \brief the Mehrotra interior point driver of the reduced SOCCP of the
   * contact-friction problem
   *
   * This class implements the primal-dual interior point method of
   * V. Acary, P. Armand, H. M. Nguyen, *Solving contact problems with
   * Coulomb friction using an interior point algorithm and path following
   * techniques*, CMAME 461 Part C, 2026, 119227, Algorithm 1, on the
   * reduced second-order cone complementarity problem (issue #599, phase 2):
   *
   * `W rt + q + E s = wt`, `s = ell(wt)`, `wt (.) rt = tau e`,
   * `(wt, rt) in int K^2`
   *
   * in the rescaled variables of the paper (the `P_mu` change of
   * variables: the cones are the standard Lorentz cones of dimension
   * `d = mesh_dimension`, `mu = 1`): `rt` the reactions, one block of
   * `d` entries per contact node, in the Coulomb cone
   * `|rt_T| <= rt_0`; `wt` the modified kinematic vectors, the de Saxcé
   * term `E s` injected in the normal components; `s` the auxiliary
   * variables, the tangential norms `ell(wt)`; `(.)` the Jordan product
   * of the Euclidean Jordan algebra attached to the Lorentz cones
   * (appendix A of the paper); `tau` the barrier parameter.
   *
   * The driver is the scope 2 core of the interior point resolution: it
   * replaces the active-set combinatorics and the augmented Lagrangian
   * fixed point by the path following of the central path, the contact
   * states emerging from it (`rt = 0`: take-off; `wt = 0`: sticking;
   * `rt` on the cone boundary with `wt_T` opposite: sliding). The
   * friction-only scope 1 resolution, wired in the constrained Newton
   * solver, is the ball section of the same problem and is carried by
   * `InteriorPointFriction`; this driver is the full cone system, whose
   * wiring in the solver is the phase 2 work item.
   *
   * The driver runs on the dense reduced system (`W` the Schur
   * complement `B A^-1 B^T` of the contact rows); the sparse extended
   * assembly of the phase 2 wiring reuses the Jordan primitives and the
   * step-length rules of this class.
   *
   * \see InteriorPointFriction
   */
  struct MFEM_MGIS_EXPORT InteriorPointContact {
    /*!
     * \brief the Mehrotra heuristics of Algorithm 1 of the paper
     *
     * The defaults are the values of the paper (section 5): the algorithm
     * is heuristic, the parameters are adjustable according to the context
     * and there is no proof or guarantee of convergence.
     */
    struct Parameters {
      /// \brief the predictor gate threshold on the barrier parameter
      real eta1 = 1e-10;
      /// \brief the centering exponent coefficient
      real eta2 = 3;
      /// \brief the centering exponent floor
      real eta3 = 1;
      /// \brief the fraction-to-the-boundary parameter floor
      real gamma1 = 0.9;
      /// \brief the fraction-to-the-boundary parameter increment
      real gamma2 = 0.09;
      /// \brief the predictor gate: the non-smooth residual stalls against
      /// the complementarity when its square is above c1 times the square
      /// of the complementarity residual
      real c1 = 1;
      /// \brief the affine correction is canceled when sigma >= c2
      real c2 = 0.5;
      /// \brief the initial fraction-to-the-boundary parameter
      real gamma0 = 0.99;
      /// \brief the step length below which the iteration fails
      real step_floor = 1e-11;
      /// \brief the upper bound of the centering parameter: the predictor
      /// gate and the affine scaling update cap the centering reduction at
      /// this value (the Mehrotra 0.998 convention)
      real sigma_max = 0.998;
      /// \brief the factor applied to the starting point of the paper
      real starting_point = 1;
      /// \brief the factor by which the tangential parts of the reactions of
      /// the starting point are multiplied, between -1 and 1
      real starting_friction = 1;
      /// \brief the magnitude of the products of the reactions and of the
      /// kinematic vectors to which the tolerance of the stopping test is
      /// relative
      real complementarity = 1;
    };  // end of struct Parameters

    /*!
     * \brief the record of one iteration of the driver
     */
    struct IterationInfo {
      /// \brief the iteration index
      std::size_t iteration = 0;
      /// \brief the barrier parameter: tau = wt^T rt / n
      real barrier = 0;
      /// \brief the residual of the stopping test (equation (38))
      real residual = 0;
      /// \brief the smallest cone determinant over the blocks of rt and wt:
      /// the iterates are strictly interior at every iteration
      real min_det = 0;
    };  // end of struct IterationInfo

    /*!
     * \brief the result of the driver
     */
    struct Result {
      /// \brief the reactions, flat, one block of d entries per node
      mfem::Vector rt;
      /// \brief the modified kinematic vectors, same layout as rt
      mfem::Vector wt;
      /// \brief the auxiliary variables, one per node
      mfem::Vector s;
      /// \brief the displacement correction of the extended route (the
      /// sparse coupled system): empty for
      /// the reduced route, whose structural degrees of freedom are
      /// condensed out
      mfem::Vector du;
      /// \brief true when the stopping test (equation (38)) was satisfied
      bool converged = false;
      /// \brief the number of iterations performed
      std::size_t iterations = 0;
      /// \brief the residual of the stopping test at the return
      real residual = 0;
      /// \brief the failure reason: "", "step length", "max iterations",
      /// "singular Jacobian", "invalid problem"
      std::string failure;
      /// \brief the iteration records, when the tracking was requested
      std::vector<IterationInfo> trace;
    };  // end of struct Result

    /*!
     * \brief the Jordan product of two cone vectors of dimension d:
     * `(x (.) y)_0 = x_0 y_0 + x̄·ȳ`, `(x (.) y)_T = x_0 ȳ + y_0 x̄`
     * (appendix A of the paper)
     * \param[in] x: the first cone vector
     * \param[in] y: the second cone vector
     * \param[out] out: the Jordan product, `d` entries
     * \param[in] d: the cone dimension
     */
    static void jprod(const real* x, const real* y, real* out, int d);
    /*!
     * \brief the determinant of a cone vector: `det(x) = x_0^2 - |x̄|^2`
     * \param[in] x: the cone vector
     * \param[in] d: the cone dimension
     */
    [[nodiscard]] static real coneDet(const real* x, int d);
    /*!
     * \brief the tangential norm `ell_i = |wt_i,T|` of a cone vector
     * \param[in] wt: the cone vector
     * \param[in] d: the cone dimension
     */
    [[nodiscard]] static real tangentialNorm(const real* wt, int d);
    /*!
     * \brief true if the contact state is feasible: the auxiliary variables
     * `s` are positive and, at each node, the reaction and kinematic cone
     * vectors are strictly in the cone (positive normal component and
     * positive cone determinant)
     * \param[in] rt: the reactions, flat, one block of `d` entries per node
     * \param[in] wt: the kinematic vectors, same layout as rt
     * \param[in] s: the auxiliary variables, `n` entries
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \return the feasibility flag
     */
    [[nodiscard]] static bool isConeStateFeasible(const real* rt,
                                                  const real* wt,
                                                  const real* s,
                                                  int n,
                                                  int d);
    /*!
     * \brief the greatest alpha in [0, 1] such that
     * `shrink*x + alpha*dx` is in the cone of dimension d
     *
     * The constraints: `y_0 = shrink*x_0 + alpha*dx_0 >= 0` and
     * `det(y) >= 0`, a quadratic in alpha with positive constant term
     * for x in the interior of the cone and shrink > 0.
     * \param[in] x: the point of the cone
     * \param[in] dx: the step direction
     * \param[in] shrink: the convexity parameter of the step
     * \param[in] d: the cone dimension
     */
    [[nodiscard]] static real coneStepBound(const real* x,
                                            const real* dx,
                                            real shrink,
                                            int d);
    /*!
     * \brief the step length keeping `(rt, wt) + alpha (drt, dwt)` in the
     * cones: the greatest alpha in [0, 1] over the blocks of rt and wt
     * \param[in] rt: the reactions, flat, one block of `d` entries per node
     * \param[in] wt: the modified kinematic vectors, same layout as rt
     * \param[in] drt: the reaction corrections, same layout as rt
     * \param[in] dwt: the kinematic corrections, same layout as wt
     * \param[in] shrink: the convexity parameter of the step
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     */
    [[nodiscard]] static real fractionToBoundary(const real* rt,
                                                 const real* wt,
                                                 const real* drt,
                                                 const real* dwt,
                                                 real shrink,
                                                 int n,
                                                 int d);
    /*!
     * \brief run the Mehrotra interior point method on the reduced SOCCP
     * \param[in, out] ctx: execution context
     * \param[in] W: the Schur complement `B A^-1 B^T` of the contact rows,
     * `(n d) x (n d)`
     * \param[in] q: the gap-driven term, `n d` entries
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension: `mesh_dimension` for a contact with
     * friction, 1 in the frictionless limit
     * \param[in] tol: the tolerance of the stopping test (equation (38)),
     * in the regime `1e-3` to `1e-14` of the paper
     * \return the result: the starting point is the dimensionless point of
     * the paper, `rt_i = wt_i = (1.0, 0.1, ..., 0.1)`, `s_i = ell(wt)_i`
     * \note a singular Jacobian is a failure; the paper tried several
     * regularization techniques without improvement (section 5)
     */
    [[nodiscard]] static Result solve(Context& ctx,
                                      const mfem::DenseMatrix& W,
                                      const mfem::Vector& q,
                                      const int n,
                                      const int d,
                                      const real tol);
    /*!
     * \brief run the Mehrotra interior point method on the reduced SOCCP
     * \param[in, out] ctx: execution context
     * \param[in] W: the Schur complement `B A^-1 B^T` of the contact rows,
     * `(n d) x (n d)`
     * \param[in] q: the gap-driven term, `n d` entries
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension: `mesh_dimension` for a contact with
     * friction, 1 in the frictionless limit
     * \param[in] tol: the tolerance of the stopping test (equation (38)),
     * in the regime `1e-3` to `1e-14` of the paper
     * \param[in] params: the Mehrotra heuristics
     * \param[in] track: record the iteration trace (the barrier, the
     * residual and the interiority per iteration)
     * \param[in] max_iter: the maximum number of iterations
     * \return the result
     * \see solve
     */
    [[nodiscard]] static Result solve(Context& ctx,
                                      const mfem::DenseMatrix& W,
                                      const mfem::Vector& q,
                                      const int n,
                                      const int d,
                                      const real tol,
                                      const Parameters& params,
                                      const bool track = false,
                                      const std::size_t max_iter = 200);
    /*!
     * \brief run the Mehrotra interior point method on a linear model of
     * the contact-friction SOCCP, with the default parameters
     * \param[in, out] ctx: execution context
     * \param[in] model: the linear model of the iteration
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension: `mesh_dimension` for a contact with
     * friction, 1 in the frictionless limit
     * \param[in] tol: the tolerance of the stopping test (equation (38))
     * \return the result
     */
    [[nodiscard]] static Result solve(Context& ctx,
                                      const InteriorPointContactModel& model,
                                      const int n,
                                      const int d,
                                      const real tol) {
      return solve(ctx, model, n, d, tol, Parameters{}, false, 200);
    }
    /*!
     * \brief run the Mehrotra interior point method on a linear model of
     * the contact-friction SOCCP
     *
     * The iteration is the skeleton of Algorithm 1 of the paper (the
     * predictor gate, the affine scaling step, the centering exponent, the
     * corrector and the fraction-to-the-boundary rules); the linear algebra
     * underneath is the model's: the reduced route (the dense Schur
     * complement, `InteriorPointContactReducedModel`) or the extended sparse
     * coupled system (`InteriorPointContactExtendedModel`).
     * \param[in, out] ctx: execution context
     * \param[in] model: the linear model of the iteration
     * \param[in] n: the number of contact nodes: zero is valid, a parallel
     * process owning no local contact row runs the iteration with empty
     * cone blocks (the reductions of the model keep the control flow uniform
     * across the processes)
     * \param[in] d: the cone dimension: `mesh_dimension` for a contact with
     * friction, 1 in the frictionless limit
     * \param[in] tol: the tolerance of the stopping test (equation (38))
     * \param[in] params: the Mehrotra heuristics
     * \param[in] track: record the iteration trace
     * \param[in] max_iter: the maximum number of iterations
     * \return the result: the solution blocks and the displacement correction
     * of the extended route (empty for the reduced one)
     * \see InteriorPointContactModel
     */
    [[nodiscard]] static Result solve(Context& ctx,
                                      const InteriorPointContactModel& model,
                                      const int n,
                                      const int d,
                                      const real tol,
                                      const Parameters& params,
                                      const bool track = false,
                                      const std::size_t max_iter = 200);
    //! \brief destructor
    ~InteriorPointContact() = default;
  };  // end of struct InteriorPointContact

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACT_HXX */