/*!
 * \file include/MFEMMGIS/BoundaryConditions/DirichletBoundaryConditionBase.hxx
 * \brief  This file declares the `DirichletBoundaryConditionBase` class
 * \author Thomas Helfer
 * \date   18/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_DIRICHLETBOUNDARYCONDITIONBASE_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_DIRICHLETBOUNDARYCONDITIONBASE_HXX

#include <memory>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"

namespace mfem_mgis {

  // forward declaration
  struct FiniteElementDiscretization;

  //! \brief base class for defining Dirichlet boundary conditions.
  struct MFEM_MGIS_EXPORT DirichletBoundaryConditionBase
      : AbstractDirichletBoundaryCondition {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: ids of the boundary
     * \param[in] c: component of the unknowns treated by this boundary
     * condition.
     */
    DirichletBoundaryConditionBase(const FiniteElementDiscretization& fed,
                                   const std::vector<size_type>& bid,
                                   const size_type c);
    //
    std::vector<size_type> getHandledDegreesOfFreedom() const override;
    /*!
     * \brief return the loading evolution manager the boundary condition is
     * bound to
     * \return empty, as boundary conditions deriving from this class are not
     * bound to a problem by default
     */
    OptionalReference<const LoadingEvolutionManager>
    getLoadingEvolutionManager() const noexcept override;
    //! \brief destructor
    ~DirichletBoundaryConditionBase() override;

   protected:
    //! \brief list of degrees of freedom handled by the boundary conditions
    std::vector<size_type> dofs;
  };  // end of struct DirichletBoundaryConditionBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_DIRICHLETBOUNDARYCONDITIONBASE_HXX \
        */
