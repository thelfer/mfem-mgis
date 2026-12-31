/*!
 * \file   MGISForward.hxx
 * \brief  This file forward declares the `Behaviour` class of MGIS and
 * declares the `Hypothesis` alias
 * \author Thomas Helfer
 * \date   26/08/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_MGISFORWARD_HXX
#define LIB_MFEM_MGIS_MGISFORWARD_HXX

#include "MGIS/Behaviour/Hypothesis.hxx"

namespace mgis {

  namespace behaviour {

    struct Behaviour;

  }  // end of namespace behaviour

}  // end of namespace mgis

namespace mfem_mgis {

  //! \brief a simple alias to the `MGIS` enumeration of modelling hypotheses
  using Hypothesis = mgis::behaviour::Hypothesis;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_MGISFORWARD_HXX */
