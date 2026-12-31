/*!
 * \file   MFEMMGIS/TimeStepStage.hxx
 * \brief  This file imports the `TimeStepStage` enumeration from MGIS
 * \author Thomas Helfer
 * \date   24/01/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_TIMESTEPSTAGE_HXX
#define LIB_MFEM_MGIS_TIMESTEPSTAGE_HXX

#include "MGIS/Behaviour/TimeStepStage.hxx"

namespace mfem_mgis {

  using mgis::behaviour::bts;
  using mgis::behaviour::ets;
  using mgis::behaviour::TimeStepStage;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_TIMESTEPSTAGE_HXX */
