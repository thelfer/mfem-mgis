/*!
 * \file   include/MFEMMGIS/BehaviourIntegratorIdentifier.hxx
 * \brief  This file declares the `BehaviourIntegratorIdentifier` structure
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BEHAVIOURINTEGRATORIDENTIFIER_HXX
#define LIB_MFEM_MGIS_BEHAVIOURINTEGRATORIDENTIFIER_HXX

#include <compare>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief identifies a behaviour integrator
   *
   * A behaviour integrator is identified by the identifier of the material the
   * behaviour integrator belongs to and by its own identifier.
   *
   * \note this structure is sortable and can be used as a key in standard
   * associative containers.
   */
  struct BehaviourIntegratorIdentifier {
    //! \brief identifier of the material the behaviour integrator belongs to
    size_type material;
    //! \brief identifier of the behaviour integrator
    size_type identifier;
    /*!
     * \brief comparison operator
     * \return the ordering of the two identifiers
     */
    constexpr auto operator<=>(
        const BehaviourIntegratorIdentifier&) const noexcept = default;
  };  // end of struct BehaviourIntegratorIdentifier

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BEHAVIOURINTEGRATORIDENTIFIER_HXX */
