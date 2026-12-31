/*!
 * \file   include/MFEMMGIS/BehaviourIntegratorTraits.hxx
 * \brief  This file declares the `BehaviourIntegratorTraits` class
 * \author Thomas Helfer
 * \date   06/04/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_BEHAVIOURINTEGRATORTRAITS_HXX
#define LIB_MFEMMGIS_BEHAVIOURINTEGRATORTRAITS_HXX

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
    /*!
     * \brief if the radius of the integration points is required
     *
     * The behaviour laws defined under the axisymmetrical modelling hypotheses
     * depend on the circumferential strain \f$ u_r / r \f$, where \f$ u_r \f$
     * is the radial displacement of the integration point and \f$ r \f$ its
     * radius, i.e. the first coordinate of its physical position. The CRTP
     * bases then give the radius of each integration point to the methods of
     * the generated classes.
     */
    static constexpr bool requiresRadius = false;
    /*!
     * \brief if the computation of the inner forces requires the shape
     * functions
     *
     * The inner forces of the behaviours defined with a deformation gradient
     * depend on the circumferential strain \f$ u_r / r \f$: the shape
     * functions are required to compute the radial displacement of the
     * integration point. The CRTP bases then give the shape functions to the
     * inner forces.
     */
    static constexpr bool innerForcesComputationRequiresShapeFunctions = false;
  };  // end of struct BehaviourIntegratorTraits

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_BEHAVIOURINTEGRATORTRAITS_HXX */
