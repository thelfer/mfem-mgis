/*!
 * \file   src/AbstractNonLinearSolver.cxx
 * \brief  This file implements the `AbstractNonLinearSolver` class
 * \author Thomas Helfer
 * \date   20/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  AbstractNonLinearSolver::AbstractNonLinearSolver(
      NonLinearEvolutionProblemImplementation<true> &p)
      : IterativeSolver(p.getFiniteElementSpace().GetComm()) {
  }  // end of AbstractNonLinearSolver

#endif /* MFEM_USE_MPI */

  AbstractNonLinearSolver::AbstractNonLinearSolver(
      NonLinearEvolutionProblemImplementation<false> &) {
  }  // end of AbstractNonLinearSolver

  AbstractNonLinearSolver::~AbstractNonLinearSolver() = default;

}  // end of namespace mfem_mgis