/*!
 * \file   src/PostProcessingBase.cxx
 * \brief  This file implements the `PostProcessingBase` class.
 * \author Thomas Helfer
 * \date   29/09/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PostProcessing/PostProcessingBase.hxx"

namespace mfem_mgis {

  std::map<std::string, std::string>
  PostProcessingBase::getParametersDescription() noexcept {
    return {{"AllTimeSteps",
             "boolean stating if the fields must be written at each time step "
             "or only at the end time steps marked by the user as  "
             "post-processing times (default option)"}};
  }  // end of getParametersDescription

  PostProcessingBase::PostProcessingBase(PhysicalSystem &ps,
                                         const Parameters &params,
                                         const bool defaultAllTimeStepsValue)
      : physicalSystem(ps),
        allTimeSteps(get_if<bool>(
            throwing, params, "AllTimeSteps", defaultAllTimeStepsValue)) {}

  PhysicalSystem &PostProcessingBase::getPhysicalSystem() {
    return this->physicalSystem;
  }

  const PhysicalSystem &PostProcessingBase::getPhysicalSystem() const {
    return this->physicalSystem;
  }

  bool
  PostProcessingBase::hasExecuteInitialPostProcessingTasksAlreadyBeenCalled()
      const noexcept {
    return this->executeInitialPostProcessingAlreadyBeenCalled;
  }

  bool PostProcessingBase::executeInitialPostProcessingTasks(
      Context &, const real) noexcept {
    this->executeInitialPostProcessingAlreadyBeenCalled = true;
    return true;
  }  // end of executeInitialPostProcessingTasks

  PostProcessingBase::~PostProcessingBase() noexcept = default;

}  // namespace mfem_mgis