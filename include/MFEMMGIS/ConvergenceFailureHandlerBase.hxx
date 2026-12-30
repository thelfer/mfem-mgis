/*!
 * \file   MFEMMGIS/ConvergenceFailureHandlerBase.hxx
 * \brief  This file declares the `ConvergenceFailureHandlerBase` class
 * \date   04/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONVERGENCEFAILUREHANDLERBASE_HXX
#define LIB_MFEM_MGIS_CONVERGENCEFAILUREHANDLERBASE_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractConvergenceFailureHandler.hxx"

namespace mfem_mgis {

  //! \brief a common base class for convergence failure handlers
  struct MFEM_MGIS_EXPORT ConvergenceFailureHandlerBase
      : AbstractConvergenceFailureHandler {
    //! \brief constructor
    ConvergenceFailureHandlerBase() noexcept;
    //! \brief destructor
    ~ConvergenceFailureHandlerBase() noexcept override;
  };

}  // end of namespace mfem_mgis

#endif /*LIB_MFEM_MGIS_CONVERGENCEFAILUREHANDLERBASE_HXX */
