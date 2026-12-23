/*!
 * \file   src/AbstractBoundaryCondition.cxx
 * \brief  This file implements the `AbstractBoundaryCondition` class
 * \author Thomas Helfer
 * \date   27/09/2024
 */

#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"

namespace mfem_mgis {

  const LoadingEvolutionManager*
  AbstractBoundaryCondition::getLoadingEvolutionManager() const noexcept {
    return nullptr;
  }  // end of getLoadingEvolutionManager

  AbstractBoundaryCondition::~AbstractBoundaryCondition() = default;

}  // end of namespace mfem_mgis
