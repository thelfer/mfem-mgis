/*!
 * \file   include/MFEMMGIS/BehaviourIntegratorTraits.hxx
 * \brief  This file declares the `BehaviourIntegratorTraits` class
 * \author Thomas Helfer
 * \date   06/04/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BEHAVIOURINTEGRATORTRAITS_HXX
#define LIB_MFEM_MGIS_BEHAVIOURINTEGRATORTRAITS_HXX

#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief a traits class aimed at specializing the
   * `StandardBehaviourIntegratorCRTPBase` and
   * `FBarBehaviourIntegratorCRTPBase` classes.
   */
  template <typename BehaviourIntegrator>
  struct BehaviourIntegratorTraits {
    //! \brief number of components of the unknowns
    static constexpr size_type unknownsSize = 0u;
    //! \brief if the computation of the gradients requires the shape functions
    static constexpr bool gradientsComputationRequiresShapeFunctions = false;
    /*!
     * \brief if the computation of the gradients requires the derivatives of
     * the shape functions
     */
    static constexpr bool
        gradientsComputationRequiresShapeFunctionsDerivatives = false;
    //! \brief if the external state variables are updated from the unknowns
    static constexpr bool updateExternalStateVariablesFromUnknownsValues =
        false;
  };  // end of struct BehaviourIntegratorTraits

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BEHAVIOURINTEGRATORTRAITS_HXX */
