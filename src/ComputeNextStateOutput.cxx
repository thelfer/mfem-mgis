/*!
 * \file   src/ComputeNextStateOutput.cxx
 * \brief  This file implements the ComputeNextStateOutput class
 * \date   28/08/2024
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/ComputeNextStateOutput.hxx"

namespace mfem_mgis {

  ComputeNextStateOutput::ComputeNextStateOutput() noexcept = default;
  ComputeNextStateOutput::ComputeNextStateOutput(
      ComputeNextStateOutput &&) noexcept = default;
  ComputeNextStateOutput::ComputeNextStateOutput(
      const ComputeNextStateOutput &) noexcept = default;
  ComputeNextStateOutput &ComputeNextStateOutput::operator=(
      ComputeNextStateOutput &&) noexcept = default;
  ComputeNextStateOutput &ComputeNextStateOutput::operator=(
      const ComputeNextStateOutput &) noexcept = default;
  ComputeNextStateOutput::~ComputeNextStateOutput() noexcept = default;

}  // end of namespace mfem_mgis
