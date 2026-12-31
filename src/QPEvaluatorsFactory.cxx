/*!
 * \file   src/QPEvaluatorsFactory.cxx
 * \brief  This file implements the QPEvaluatorsFactory class.
 * \author Thomas Helfer
 * \date   07/10/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/QPEvaluator/AbstractQPEvaluator.hxx"
#include "MFEMMGIS/QPEvaluator/AbstractQPEvaluatorGenerator.hxx"
#include "MFEMMGIS/QPEvaluator/QPEvaluatorDescription.hxx"
#include "MFEMMGIS/QPEvaluator/QPEvaluatorsFactory.hxx"

namespace mfem_mgis::internal {


}  // end of namespace mfem_mgis::internal

namespace mfem_mgis {
  //
  //   static ExitStatus merge(
  //       Context &ctx,
  //       QPEvaluatorsFactory::LocalDependenciesAnalysisOutput &r,
  //       const QPEvaluatorsFactory::LocalDependenciesAnalysisOutput &r2)
  //       noexcept {
  //     if (r2.shallContinue()) {
  //       return ExitStatus::success;
  //     }
  //     r.setStatus(r2);
  //     if (r2 == AdvancedExitStatus::unrecoverableError) {
  //       r.missingIPDependencies.clear();
  //       return ExitStatus::failure;
  //     }
  //     for (const auto &d2 : r2.missingIPDependencies) {
  //       auto p2 = r.missingIPDependencies.begin();
  //       auto p2e = r.missingIPDependencies.end();
  //       const auto p3 = std::find_if(p2, p2e, [&d2](const auto &dep) {
  //         return dep.getName() == d2.getName();
  //       });
  //       if (p3 == p2e) {
  //         r.missingIPDependencies.push_back(d2);
  //         continue;
  //       }
  //       if (p3->getNumRows() != d2.getNumRows()) {
  //         r.setStatus(AdvancedExitStatus::unrecoverableError);
  //         r.missingIPDependencies.clear();
  //         return ctx.registerErrorMessage(
  //             "dependency '" + d2.getName() +
  //             "' is multiply defined with inconsistent size");
  //       }
  //       if (p3->getNumCols() != d2.getNumCols()) {
  //         r.setStatus(AdvancedExitStatus::unrecoverableError);
  //         r.missingIPDependencies.clear();
  //         return ctx.registerErrorMessage(
  //             "dependency '" + d2.getName() +
  //             "' is multiply defined with inconsistent size");
  //       }
  //     }
  //     return ExitStatus::success;
  //   }  // end of merge
  //
  //   static InvalidResult reportMissingGenerator(Context &ctx,
  //                                               const MeshSet &m,
  //                                               const TimeStepStage s,
  //                                               const std::string &n)
  //                                               noexcept {
  //     return ctx.registerErrorMessage(
  //         "no generator named '" + n + "' declared on " +
  //         QPEvaluatorsFactory::getLocationDescription(m, s));
  //   }  // end of reportMissingGenerator
  //
  //   static InvalidResult reportMissingGenerator(Context &ctx,
  //                                               const MeshSet &m,
  //                                               const QuadId qid,
  //                                               const TimeStepStage s,
  //                                               const std::string &n)
  //                                               noexcept {
  //     return ctx.registerErrorMessage(
  //         "no generator named '" + n + "' declared on " +
  //         QPEvaluatorsFactory::getLocationDescription(m, qid, s));
  //   }  // end of reportMissingGenerator
  //
  //   std::string QPEvaluatorsFactory::getLocationDescription(
  //       const MeshSet &m, const QuadId qid, const TimeStepStage s) noexcept {
  //     const auto tss = [&s]() -> std::string {
  //       if (s == TimeStepStage::endOfTimeStep) {
  //         return "end";
  //       }
  //       return "beginning";
  //     };
  //     return "mesh set '" + m.getName() + "' for quadrature '" +
  //     toString(qid) +
  //            "' at the " + tss() + " of the time step";
  //   }  // end of getLocationDescription
  //
  //   std::string QPEvaluatorsFactory::getLocationDescription(
  //       const MeshSet &m, const TimeStepStage s) noexcept {
  //     const auto tss = [&s]() -> std::string {
  //       if (s == TimeStepStage::endOfTimeStep) {
  //         return "end";
  //       }
  //       return "beginning";
  //     };
  //     return "mesh set '" + m.getName() + "' for unspecified quadrature at
  //     the " +
  //            tss() + " of the time step";
  //   }  // end of getLocationDescription
  //
  //   QPEvaluatorsFactory::QPEvaluatorsFactory(ResourcesManager &m) noexcept
  //       : resourcesManager_(m) {}  // end of QPEvaluatorsFactory
  //


  //  QPEvaluatorsFactory::~QPEvaluatorsFactory() noexcept = default;

}  // namespace mfem_mgis
