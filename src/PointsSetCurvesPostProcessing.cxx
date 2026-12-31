/*!
 * \file   src/PointsSetCurvesPostProcessing.cxx
 * \brief  This file implements the `PointsSetCurvesPostProcessing` class
 * \author Thomas Helfer
 * \date   29/09/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <locale>
#include <iterator>
#include <algorithm>
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/PostProcessing/AbstractCurve.hxx"
#include "MFEMMGIS/PostProcessing/PointsSetCurvesPostProcessing.hxx"

namespace mfem_mgis {

  std::map<std::string, std::string>
  PointsSetCurvesPostProcessing::getParametersDescription() noexcept {
    auto d = PostProcessingBase::getParametersDescription();
    const auto cd = PointsSetCurvesWriter::getParametersDescription();
    d.insert(cd.begin(), cd.end());
    d.insert({{"ExecuteInitialPostProcessing",
               "export values at the beginning of the first time step"}});
    return d;
  }  // end of getParametersDescription

  std::string PointsSetCurvesPostProcessing::getDescription() noexcept {
    return "a post-processing meant to write values along a points set to a "
           "file";
  }  // end of PointsSetCurvesPostProcessing

  PointsSetCurvesPostProcessing::PointsSetCurvesPostProcessing(
      PhysicalSystem &ps,
      const FiniteElementSpacesManager &manager,
      const Parameters &params)
      : PostProcessingBase(ps, params, true),
        writer(manager,
               extract(throwing,
                       params,
                       PointsSetCurvesWriter::getParametersDescription())),
        executeInitialPostProcessing(get_if<bool>(
            throwing, params, "ExecuteInitialPostProcessing", true)) {
    checkParameters(throwing, params,
                    PointsSetCurvesPostProcessing::getParametersDescription());
#pragma message("shall check that ps and manager are compatible")
  }  // end of PointsSetCurvesPostProcessing

  std::string PointsSetCurvesPostProcessing::getName() const noexcept {
    return "PointsSetCurves";
  }  // end of getName

#ifdef MFEM_USE_MPI

  bool PointsSetCurvesPostProcessing::add(
      Context &ctx, std::string_view n, const GridFunction<true> &f) noexcept {
    return this->writer.add(ctx, n, f);
  }  // end of add

#endif /* MFEM_USE_MPI */

  bool PointsSetCurvesPostProcessing::add(
      Context &ctx, std::string_view n, const GridFunction<false> &f) noexcept {
    return this->writer.add(ctx, n, f);
  }  // end of add

  bool PointsSetCurvesPostProcessing::executeInitialPostProcessingTasks(
      Context &ctx, const real t) noexcept {
    if (this->hasExecuteInitialPostProcessingTasksAlreadyBeenCalled()) {
      return true;
    }
    // the fallible work is done first: the base class call, which marks the
    // initial post-processing as already called, is the last step, so that a
    // failure leaves the post-processing to be retried on a restart, see the
    // A24 audit finding
    if (!this->writer.writeFileHeader(ctx)) {
      return false;
    }
    if (!this->writer.writeValues(ctx, {.begin = t, .end = t, .dt = 0}, bts)) {
      return false;
    }
    return PostProcessingBase::executeInitialPostProcessingTasks(ctx, t);
  }  // end of executeInitialPostProcessingTasks

  bool PointsSetCurvesPostProcessing::executePostProcessingTasks(
      Context &ctx,
      const TimeStep &ts,
      const bool isPostProcessingRequired) noexcept {
    if ((this->allTimeSteps) || isPostProcessingRequired) {
      return this->writer.writeValues(ctx, ts, ets);
    }
    return true;
  }  // end of executePostProcessingTasks

  PointsSetCurvesPostProcessing::~PointsSetCurvesPostProcessing() noexcept =
      default;

}  // end of namespace mfem_mgis