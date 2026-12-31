/*!
 * \file   src/AccelerationAlgorithm.cxx
 * \brief  This file implements the acceleration algorithm factory.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */
#include <memory>
#include <string>
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/Alternate2DeltaAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateDelta2Acceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateSecantAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CastemAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossSecantAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/Crossed2DeltaAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossedDelta2Acceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/IronsTuckAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SecantAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SteffensenAcceleration.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/UAndersonAcceleration.hxx"
namespace mfem_mgis {
  std::unique_ptr<AccelerationAlgorithm> make_acceleration_algorithm(
      const std::string& name, const Parameters& model_parameters) {
    if (name == "CrossSecant") {
      return std::make_unique<CrossSecantAcceleration>(model_parameters);
    }
    if (name == "UAnderson") {
      return std::make_unique<UAndersonAcceleration>(model_parameters);
    }
    if (name == "Steffensen") {
      return std::make_unique<SteffensenAcceleration>(model_parameters);
    }
    if (name == "Secant") {
      return std::make_unique<SecantAcceleration>(model_parameters);
    }
    if (name == "AlternateSecant") {
      return std::make_unique<AlternateSecantAcceleration>(model_parameters);
    }
    if (name == "Alternate2Delta") {
      return std::make_unique<Alternate2DeltaAcceleration>(model_parameters);
    }
    if (name == "AlternateDelta2") {
      return std::make_unique<AlternateDelta2Acceleration>(model_parameters);
    }
    if (name == "CrossedDelta2") {
      return std::make_unique<CrossedDelta2Acceleration>(model_parameters);
    }
    if (name == "Crossed2Delta") {
      return std::make_unique<Crossed2DeltaAcceleration>(model_parameters);
    }
    if (name == "IronsTuck") {
      return std::make_unique<IronsTuckAcceleration>(model_parameters);
    }
    if (name == "Castem") {
      return std::make_unique<CastemAcceleration>(model_parameters);
    }
    return nullptr;
  }  // end of make_acceleration_algorithm
}  // end of namespace mfem_mgis