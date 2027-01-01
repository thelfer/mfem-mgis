/*!
 * \file   src/RebuildingLinearSolver.cxx
 * \brief  This file implements the `RebuildingLinearSolver` class
 * \author Thomas Helfer
 * \date   01/01/2027
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <utility>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"
#include "MFEMMGIS/RebuildingLinearSolver.hxx"

#ifdef MFEM_USE_MPI

namespace mfem_mgis {

  RebuildingLinearSolver::RebuildingLinearSolver(
      std::function<LinearSolverHandler(Context&)> r,
      LinearSolverHandler&& h)
      : mfem::Solver(h.linear_solver->Height(), h.linear_solver->Width(),
                     h.linear_solver->iterative_mode),
        rebuild(std::move(r)),
        linear_solver(std::move(h.linear_solver)),
        preconditioner(std::move(h.preconditioner)),
        prepared_height(std::nullopt) {
  }  // end of constructor

  RebuildingLinearSolver::~RebuildingLinearSolver() = default;

  void RebuildingLinearSolver::rebuildIfNeeded(const int height) {
    // nothing to rebuild if there is no recipe or if the linear solver has
    // already been prepared for this height
    if (!this->rebuild) {
      return;
    }
    if (this->prepared_height && (*(this->prepared_height) == height)) {
      return;
    }
    // the first setup does not require a rebuild: the linear solver is fresh
    if (!this->prepared_height) {
      this->prepared_height = height;
      return;
    }
    // the size of the system changed: the workspace allocated by the Krylov
    // solvers of hypre at the first setup does not match, hence the linear
    // solver and its preconditioner are rebuilt from scratch, see issue #610
    Context ctx;
    auto handler = this->rebuild(ctx);
    if (isInvalid(handler)) {
      abort("RebuildingLinearSolver: internal error, the linear solver cannot "
            "be rebuilt, see issue #610");
    }
    this->linear_solver = std::move(handler.linear_solver);
    this->preconditioner = std::move(handler.preconditioner);
    this->prepared_height = height;
  }  // end of rebuildIfNeeded

  void RebuildingLinearSolver::SetOperator(const mfem::Operator& op) {
    this->rebuildIfNeeded(op.Height());
    this->linear_solver->SetOperator(op);
    this->height = op.Height();
    this->width = op.Width();
  }  // end of SetOperator

  void RebuildingLinearSolver::Mult(const mfem::Vector& b,
                                    mfem::Vector& x) const {
    this->linear_solver->iterative_mode = this->iterative_mode;
    this->linear_solver->Mult(b, x);
  }  // end of Mult

}  // end of namespace mfem_mgis

#endif /* MFEM_USE_MPI */