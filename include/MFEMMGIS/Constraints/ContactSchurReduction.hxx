/*!
 * \file   include/MFEMMGIS/Constraints/ContactSchurReduction.hxx
 * \brief  This file declares the `ContactSchurReduction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONTACTSCHURREDUCTION_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONTACTSCHURREDUCTION_HXX

#include <string>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem {
  // forward declaration: the linear solver is passed by reference
  class Solver;
}  // namespace mfem

namespace mfem_mgis {

  // forward declaration
  struct Context;

  /*!
   * \brief condensation of the structural degrees of freedom in the
   * contact-friction interior point resolution
   *
   * This class forms the reaction-only (reduced) second-order cone
   * complementarity problem of the contact-friction problem by eliminating
   * the structural displacement increments between the equilibrium and the
   * contact kinematics (issue #599, phase 2, `ipm-soccp-spec.md`,
   * section 3.4, equation (24) of Acary/Armand/Nguyen, CMAME 2026):
   *
   * `A du - B_t^T rt = -res`, `B_t du + w_t + E s = wt`
   *
   * with `A` the free structural tangent (the reduced Jacobian, the contact
   * rows not being imposed), `B_t` the rescaled contact row matrix (one
   * block of `d` rows per contacted node: the normal rows unscaled, the
   * tangential rows scaled by the friction coefficient, composing with the
   * node scale of the library rows), `res` the structural residual without
   * the contact loads, `w_t` the gap-driven kinematic term and
   * `s = ell(wt)` the auxiliary variables. Eliminating `du` gives the
   * reduced system
   *
   * `W rt + q + E s = wt`, `s = ell(wt)`, `wt (.) rt = tau e`
   *
   * with the Schur complement `W = B_t A^-1 B_t^T` (the flexibility of the
   * structure at the contact points) and the gap-driven term
   * `q = w_t - B_t A^-1 res`, which is the input of the Mehrotra driver
   * `InteriorPointContact`.
   *
   * The condensation solves `A X = B_t^T` (`nd` right-hand sides, one per
   * contact row) and `A y = res` with the provided linear solver, which is
   * factorized once (`SetOperator`) and reused (`Mult`). The reduced system
   * is dense in `nd = n d`, hence the route is meant for moderate numbers of
   * contact nodes; the extended sparse assembly is the scalable counterpart.
   *
   * \see InteriorPointContact, RigidBodyUnilateralContact
   */
  struct MFEM_MGIS_EXPORT ContactSchurReduction {
    /*!
     * \brief the result of the condensation
     */
    struct Result {
      /// \brief the Schur complement `W = B_t A^-1 B_t^T`, `(n d) x (n d)`
      mfem::DenseMatrix W;
      /// \brief the gap-driven term `q = w_t - B_t A^-1 res`, `n d` entries
      mfem::Vector q;
      /// \brief the failure reason, the empty string on success: "",
      /// "invalid problem", "solve failed"
      std::string failure;
    };  // end of struct Result

    /*!
     * \brief condense the structural degrees of freedom out of the
     * contact-friction system
     * \param[in, out] ctx: execution context
     * \param[in] ls: linear solver for the structural tangent `A`, set up by
     * the call (`SetOperator`) and reused for each right-hand side
     * \param[in] A: the free structural tangent, `N x N`, symmetric positive
     * definite
     * \param[in] B_t: the rescaled contact row matrix, `(n d) x N`
     * \param[in] res: the structural residual without the contact loads, `N`
     * entries
     * \param[in] w_t: the gap-driven kinematic term, `n d` entries
     * \return the Schur complement `W` and the gap-driven term `q`
     * \note the right-hand sides of `A X = B_t^T` are the rows of `B_t`, one
     * solve per contact row; the factorization of `A` is performed once
     */
    [[nodiscard]] static Result reduce(Context& ctx,
                                       mfem::Solver& ls,
                                       const mfem::SparseMatrix& A,
                                       const mfem::SparseMatrix& B_t,
                                       const mfem::Vector& res,
                                       const mfem::Vector& w_t);
    //! \brief destructor
    ~ContactSchurReduction() = default;
  };  // end of struct ContactSchurReduction

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONTACTSCHURREDUCTION_HXX */
