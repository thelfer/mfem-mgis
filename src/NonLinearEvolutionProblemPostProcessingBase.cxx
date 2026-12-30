/*!
 * \file src/NonLinearEvolutionProblemPostProcessingBase.cxx
 * \brief This file implements the `NonLinearEvolutionProblemPostProcessingBase`
 * class
 * \author Thomas Helfer
 * \date   04/10/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/PostProcessing/NonLinearEvolutionProblemPostProcessingBase.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  bool NonLinearEvolutionProblemPostProcessingBase<
      true>::hasExecuteInitialPostProcessingAlreadyBeenCalled() const noexcept {
    return this->executeInitialPostProcessingAlreadyCalled;
  }  // end of hasExecuteInitialPostProcessingAlreadyBeenCalled

  bool NonLinearEvolutionProblemPostProcessingBase<true>::
      executeInitialPostProcessing(
          Context&,
          NonLinearEvolutionProblemImplementation<true>&,
          const real) noexcept {
    this->executeInitialPostProcessingAlreadyCalled = true;
    return true;
  }  // end of executeInitialPostProcessing

#endif /* MFEM_USE_MPI */

  bool NonLinearEvolutionProblemPostProcessingBase<false>::
      hasExecuteInitialPostProcessingAlreadyBeenCalled() const noexcept {
    return this->executeInitialPostProcessingAlreadyCalled;
  }  // end of hasExecuteInitialPostProcessingAlreadyBeenCalled

  bool NonLinearEvolutionProblemPostProcessingBase<false>::
      executeInitialPostProcessing(
          Context&,
          NonLinearEvolutionProblemImplementation<false>&,
          const real) noexcept {
    this->executeInitialPostProcessingAlreadyCalled = true;
    return true;
  }  // end of executeInitialPostProcessing

}  // end of namespace mfem_mgis
