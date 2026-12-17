/*!
 * \file   MFEMMGIS/NonLinearSolvers/UnconstrainedNewtonSolver.hxx
 * \brief  This file declares the `UnconstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_UNCONSTRAINEDNEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_UNCONSTRAINEDNEWTONSOLVER_HXX

#include <vector>
#include <optional>
#include <functional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolverBase.hxx"

namespace mfem_mgis {

  // forward declaration
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief custom implementation of the Newton Solver for the problems
   * without multi-point constraints
   *
   * The Newton iteration loop and the default correction implementation
   * live in `NewtonSolverBase`; this class is the concrete solver selected
   * by the `Newton` name of the nonlinear solver factory for the problems
   * without multi-point constraints. The problems with multi-point
   * constraints are solved by `ConstrainedNewtonSolver`, and the `Newton`
   * name of the nonlinear solver factory selects a facade dispatching to
   * one or the other, see issue #534.
   *
   * \see NewtonSolverBase, ConstrainedNewtonSolver
   */
  struct MFEM_MGIS_EXPORT UnconstrainedNewtonSolver : public NewtonSolverBase {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    UnconstrainedNewtonSolver(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    UnconstrainedNewtonSolver(NonLinearEvolutionProblemImplementation<false>& p);
    //! \brief destructor
    ~UnconstrainedNewtonSolver() override;

   public:
    // the protected convergence-criterion hooks of the base class are exposed
    // as public, so that the NewtonSolver facade can forward the calls made
    // by the problem to the inner solver
    using NewtonSolverBase::processAdditionalConvergenceCriterionAfterPrediction;
    using NewtonSolverBase::processAdditionalConvergenceCriterionPrepareStep;
  };  // end of struct UnconstrainedNewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_UNCONSTRAINEDNEWTONSOLVER_HXX */