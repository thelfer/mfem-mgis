/*!
 * \file   src/AbstractDirichletBoundaryCondition.cxx
 * \brief  This file implements the `AbstractDirichletBoundaryCondition` class
 * \author Thomas Helfer
 * \date   18/03/2021
 */

#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"

namespace mfem_mgis {

  const LoadingEvolutionManager*
  AbstractDirichletBoundaryCondition::getLoadingEvolutionManager()
      const noexcept {
    return nullptr;
  }  // end of getLoadingEvolutionManager

  AbstractDirichletBoundaryCondition::~AbstractDirichletBoundaryCondition() =
      default;

}  // end of namespace mfem_mgis
