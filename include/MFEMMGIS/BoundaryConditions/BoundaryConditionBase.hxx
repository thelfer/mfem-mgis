/*!
 * \file   include/MFEMMGIS/BoundaryConditions/BoundaryConditionBase.hxx
 * \brief  This file declares the `BoundaryConditionBase` class
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONBASE_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONBASE_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"

namespace mfem_mgis {

  //! \brief base class for defining boundary conditions.
  struct MFEM_MGIS_EXPORT BoundaryConditionBase
      : public AbstractBoundaryCondition {
    /*!
     * \brief check the compatibility of the boundary condition with the
     * modelling hypothesis of the problem it is added to
     *
     * The default implementation refuses the axisymmetrical modelling
     * hypotheses: a boundary condition deriving from this class and built
     * from a finite element discretization does not take the axisymmetrical
     * modelling hypotheses into account, since the modelling hypothesis is
     * not known by the discretization, and the resultants it computes in an
     * axisymmetrical problem would ignore the volume measure of the solid of
     * revolution. A boundary condition which takes them into account shall
     * override this method.
     *
     * \param[in] h: modelling hypothesis of the problem
     * \return true if the boundary condition is compatible with the
     * modelling hypothesis
     */
    [[nodiscard]] bool checkCompatibility(
        const Hypothesis h) const noexcept override;
    //! \brief destructor
    ~BoundaryConditionBase() override;
  };  // end of struct BoundaryConditionBase

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONBASE_HXX */