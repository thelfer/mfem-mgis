/*!
 * \file   include/MFEMMGIS/RebuildingLinearSolver.hxx
 * \brief  This file declares the `RebuildingLinearSolver` class
 * \author Thomas Helfer
 * \date   01/01/2027
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_REBUILDINGLINEARSOLVER_HXX
#define LIB_MFEM_MGIS_REBUILDINGLINEARSOLVER_HXX

#include <functional>
#include <memory>
#include <optional>
#include "mfem/linalg/solvers.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  /*!
   * \brief a linear solver that rebuilds itself when the size of the operator
   * changes
   *
   * The Krylov solvers of hypre allocate the workspace they need at the first
   * setup and never resize it: in hypre, `hypre_FlexGMRESSetup` and
   * `hypre_GMRESSetup` create the Krylov basis, the residual vector and the
   * matvec data only if they are null, and reuse them otherwise, whereas
   * `mfem::HypreSolver::SetOperator` only resets the mfem level state. Reusing
   * such a solver across operators of different sizes therefore reads and
   * writes out of bounds and corrupts the heap, see issues #592 and #610.
   *
   * This wrapper owns a linear solver, its preconditioner and the recipe that
   * built them, provided by the linear solver factory. Each time
   * `SetOperator` is called with an operator whose height differs from the
   * height the solver has been prepared for, the recipe is run again: the
   * linear solver and its preconditioner are thus rebuilt from scratch, every
   * setup step being preserved, and the wrapper adopts the new pair. The
   * identity of the wrapper is stable, hence the references held by the problem
   * and by the nonlinear solvers remain valid.
   *
   * \note the recipe captures a reference to the finite element space used to
   * generate the linear solver: this space shall outlive the wrapper, which is
   * the case as both are owned by the problem.
   *
   * \see LinearSolverFactory, issue #610
   */
  struct MFEM_MGIS_EXPORT RebuildingLinearSolver : public mfem::Solver {
    /*!
     * \brief constructor
     * \param[in] r: recipe building the linear solver and its preconditioner
     * \param[in] h: handler owning the linear solver and its preconditioner
     */
    RebuildingLinearSolver(std::function<LinearSolverHandler(Context&)> r,
                           LinearSolverHandler&& h);
    //! \brief destructor
    ~RebuildingLinearSolver() override;
    /*!
     * \brief set the operator, rebuilding the linear solver and its
     * preconditioner if the height of the operator changed
     * \param[in] op: operator
     */
    void SetOperator(const mfem::Operator& op) override;
    /*!
     * \brief solve the linear system defined by the last operator passed to
     * `SetOperator`
     * \param[in] b: right hand side
     * \param[in, out] x: initial guess, then solution
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    /*!
     * \return the underlying linear solver
     * \note this method is meant for the functions inspecting the linear
     * solver, such as `hasConverged` or
     * `getNumberOfIterationsAtConvergence`, which shall look through the
     * wrapper
     */
    [[nodiscard]] const LinearSolver& getUnderlyingLinearSolver()
        const noexcept {
      return *this->linear_solver;
    }
    /*!
     * \return the preconditioner of the underlying linear solver, or a null
     * pointer if the underlying linear solver has no preconditioner
     */
    [[nodiscard]] const LinearSolverPreconditioner*
    getUnderlyingPreconditioner() const noexcept {
      return this->preconditioner.get();
    }

   private:
    /*!
     * \brief rebuild the linear solver and its preconditioner if the given
     * height differs from the height the solver has been prepared for
     * \param[in] height: height of the operator
     */
    void rebuildIfNeeded(int height);
    //! \brief recipe building the linear solver and its preconditioner
    std::function<LinearSolverHandler(Context&)> rebuild;
    //! \brief the underlying linear solver
    std::unique_ptr<LinearSolver> linear_solver;
    //! \brief the preconditioner of the underlying linear solver
    std::unique_ptr<LinearSolverPreconditioner> preconditioner;
    //! \brief height of the operator the linear solver has been prepared for
    std::optional<int> prepared_height;
  };  // end of struct RebuildingLinearSolver

#endif /* MFEM_USE_MPI */

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_REBUILDINGLINEARSOLVER_HXX */