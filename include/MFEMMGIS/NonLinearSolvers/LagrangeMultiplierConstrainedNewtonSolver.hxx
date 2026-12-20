/*!
 * \file   MFEMMGIS/NonLinearSolvers/LagrangeMultiplierConstrainedNewtonSolver.hxx
 * \brief  This file declares the
 * `LagrangeMultiplierConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_LAGRANGE_MULTIPLIER_CONSTRAINEDNEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_LAGRANGE_MULTIPLIER_CONSTRAINEDNEWTONSOLVER_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"

namespace mfem_mgis {

  // forward declarations
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;
  struct NonLinearEvolutionProblemImplementationBase;

  /*!
   * \brief implementation of the Newton solver enforcing the multi-point
   * constraints by Lagrange multipliers
   *
   * This solver is the Lagrange-multiplier counterpart of
   * `ConstrainedNewtonSolver`: instead of eliminating the constrained
   * degrees of freedom through a lifting map, the constraints are enforced
   * by Lagrange multipliers. At each Newton iteration, the coupled KKT
   * system
   *
   * ```
   * [ J + C^T W C  C^T ] [ du ]      [ -R(u) - C^T (lambda + W (C u - d)) ]
   * [ C            0   ] [ dlambda ] = [ d - C u                          ]
   * ```
   *
   * is solved, where `J` is the jacobian of the problem, `C` the constraint
   * matrix formed with the rows exposed by the constraints, `d` their
   * right-hand side, `R(u)` the residual of the problem and `lambda` the
   * Lagrange multipliers, which are updated at each iteration. The residual
   * monitored by the Newton iterations is augmented with the transposed
   * constraint residual `C^T W (C u - d)`, so that it does not vanish at an
   * estimate of the solution which satisfies the equilibrium equations
   * without satisfying the constraints; the (1, 1) block of the coupled
   * system is the associated jacobian `J + C^T W C`. `W` is a diagonal
   * matrix built from a characteristic stiffness of the problem and from the
   * norms of the rows of `C`: the constraint residual is then a force, which
   * can be compared to `R(u)` whatever the units. The fixed points of the
   * iterations are the solutions of the classical KKT system
   * `R(u) + C^T lambda = 0`, `C u = d`. The system is solved with a linear
   * solver able to handle indefinite systems, e.g. UMFPackSolver.
   *
   * The multipliers are first-class unknowns: they are stored in the solver
   * and returned by `getLagrangeMultipliers` without being recovered from
   * the residual. No reduction is performed: the constrained degrees of
   * freedom remain unknowns, hence there is no lifting map, no block
   * structure and no processor-locality requirement on the blocks of
   * constraints.
   *
   * The unilateral constraints are handled by the same active-set method as
   * `ConstrainedNewtonSolver`: the rows exposed by the constraints form the
   * matrix `C`, which is rebuilt when the active sets change, the
   * multipliers on the active rows being the contact pressures.
   *
   * \warning only sequential computations are supported; an exception is
   * thrown at the construction time in parallel computations
   * \warning the constrained degrees of freedom must not be handled by
   * Dirichlet boundary conditions
   * \see ConstrainedNewtonSolver
   */
  struct MFEM_MGIS_EXPORT LagrangeMultiplierConstrainedNewtonSolver
      : public NewtonSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor: parallel computations are not supported, an
     * exception is thrown
     * \param[in] p: non linear evolution problem
     */
    LagrangeMultiplierConstrainedNewtonSolver(
        NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    LagrangeMultiplierConstrainedNewtonSolver(
        NonLinearEvolutionProblemImplementation<false>& p);
    /*!
     * \brief solve the non linear problem
     * \param[in] b: right hand side, unused
     * \param[in, out] x: initial guess, then solution
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    /*!
     * \brief get the Lagrange multipliers associated with the multi-point
     * constraints
     * \param[in, out] ctx: execution context
     * \param[out] lambda: the Lagrange multipliers, sized as the total
     * number of constraint rows, ordered as the constraint rows. They
     * represent the forces required to enforce the constraints, in the
     * convention `A x + C^T lambda = f`.
     * \return true on success
     * \note the multipliers are the unknowns of the coupled system, they are
     * returned as stored in the solver. They are recovered from the solution
     * provided by the last call to `Mult`.
     */
    [[nodiscard]] bool getLagrangeMultipliers(
        Context& ctx, mfem::Vector& lambda) const noexcept;
    /*!
     * \brief set the solver parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     * \note in addition to the parameters supported by
     * `NonLinearSolverBase::setSolverParameters`, the following parameter is
     * supported:
     * - `MaximumActiveSetIterations`: the maximum number of active-set
     *   iterations performed for unilateral constraints. This parameter is
     *   optional, defaults to 100 and must be a strictly positive integer
     */
    [[nodiscard]] bool setSolverParameters(
        Context& ctx, const Parameters& params) noexcept override;
    //! \brief destructor
    ~LagrangeMultiplierConstrainedNewtonSolver() override;

   protected:
    /*!
     * \brief compute the residual
     * \param[out] r: residual monitored by the Newton iterations, given by
     * the augmented KKT residual `R(u) + C^T (lambda + W (C u - d))`
     * \param[in] u: current estimate of the unknowns
     */
    void computeResidual(mfem::Vector& r,
                         const mfem::Vector& u) const override;
    /*!
     * \brief compute the correction associated with the given residual
     * \param[out] c: opposite of the Newton correction
     * \param[in] r: augmented KKT residual
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     * \note the coupled KKT system is assembled and solved, the Lagrange
     * multipliers being updated internally
     */
    bool computeNewtonCorrection(mfem::Vector& c,
                                 const mfem::Vector& r,
                                 const mfem::Vector& u) const noexcept override;

   private:
    /*!
     * \brief build the constraint data: the constraint matrix `C` is formed
     * with the rows exposed by the constraints and the right-hand side `d`.
     * The Lagrange multipliers of the last converged resolution are kept,
     * unless the number of rows has changed
     * \return true on success
     */
    [[nodiscard]] bool buildConstraintData() const noexcept;
    /*!
     * \brief compute the characteristic stiffness of the problem, i.e. the
     * largest diagonal term of the jacobian, at the first call
     * \param[in] u: current estimate of the unknowns
     */
    void computeStiffnessScale(const mfem::Vector& u) const;
    /*!
     * \return the weight of a row in the augmented residual, which converts
     * the constraint residual of this row to a force
     * \param[in] row: row of `C`
     */
    [[nodiscard]] real getRowWeight(const int row) const noexcept;
    //! \brief pointer to the non linear evolution problem
    NonLinearEvolutionProblemImplementationBase* const problem_ptr;
    //! \brief maximum number of active-set iterations performed for
    //! unilateral constraints, set with the `MaximumActiveSetIterations`
    //! parameter of `setSolverParameters`
    int max_active_set_iterations = 100;
    //! \brief boolean stating if the constraint data has been built
    mutable bool constraint_data_is_built = false;
    //! \brief the constraint matrix `C`, formed with the rows exposed by the
    //! constraints, ordered as the constraints
    mutable mfem::SparseMatrix constraint_matrix{0, 0};
    //! \brief right-hand side `d` of the constraints, ordered as `C`
    mutable mfem::Vector constraint_rhs;
    //! \brief norms of the rows of `C`
    mutable mfem::Vector row_norms;
    //! \brief characteristic stiffness of the problem, null if not computed
    mutable real stiffness_scale = 0;
    //! \brief Lagrange multipliers associated with the rows of `C`
    mutable mfem::Vector multipliers;
    //! \brief Lagrange multipliers of the last converged resolution
    mutable mfem::Vector last_multipliers;
    //! \brief solution provided by the last call to `Mult`
    mutable mfem::Vector last_solution;
    //! \brief coupled KKT operator, `[[J + C^T W C, C^T], [C, 0]]`
    mutable std::unique_ptr<mfem::SparseMatrix> coupled_operator;
    //! \brief right-hand side of the coupled KKT system
    mutable mfem::Vector coupled_rhs;
    //! \brief solution of the coupled KKT system
    mutable mfem::Vector coupled_solution;
    //! \brief work vector, sized as the number of constraint rows
    mutable mfem::Vector work_rows;
  };  // end of struct LagrangeMultiplierConstrainedNewtonSolver

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_LAGRANGE_MULTIPLIER_CONSTRAINEDNEWTONSOLVER_HXX */
