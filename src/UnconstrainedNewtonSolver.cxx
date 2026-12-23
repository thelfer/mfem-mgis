/*!
 * \file   src/UnconstrainedNewtonSolver.cxx
 * \brief  This file implements the `UnconstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#include "MFEMMGIS/NonLinearSolvers/UnconstrainedNewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  UnconstrainedNewtonSolver::UnconstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true> &p)
      : NewtonSolverBase(p) {}  // end of UnconstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  UnconstrainedNewtonSolver::UnconstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false> &p)
      : NewtonSolverBase(p) {}  // end of UnconstrainedNewtonSolver

  UnconstrainedNewtonSolver::~UnconstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
