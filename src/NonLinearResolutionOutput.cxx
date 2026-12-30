/*!
 * \file   src/NonLinearResolutionOutput.cxx
 * \brief  This file implements the `convertToComputeNextStateOutput` function
 * \author Thomas Helfer
 * \date   04/03/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/NonLinearResolutionOutput.hxx"

namespace mfem_mgis {

  std::optional<ComputeNextStateOutput> convertToComputeNextStateOutput(
      const NonLinearResolutionOutput& output) noexcept {
    if (isInvalid(output)) {
      return {};
    }
    auto solver = Parameters{};
    solver.replaceOrInsert("InitialResidualNorm", output.initial_residual_norm);
    solver.replaceOrInsert("FinalResidualNorm", output.final_residual_norm);
    solver.replaceOrInsert("NumberOfIterations", output.iterations);
    solver.replaceOrInsert("Iterations", output.iterations_information);
    auto p = ComputeNextStateOutput{};
    p.replaceOrInsert("Solver", solver);
    return p;
  }  // end of convertToComputeNextStateOutput

}  // end of namespace mfem_mgis
