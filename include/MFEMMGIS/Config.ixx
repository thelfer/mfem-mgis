
/*!
 * \file   include/MFEMMGIS/Config.ixx
 * \brief  This file implements the inline functions declared in `Config.hxx`
 * \author Thomas Helfer
 * \date   19/06/2018
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONFIG_IXX
#define LIB_MFEM_MGIS_CONFIG_IXX

#include <utility>
#include "MGIS/Raise.hxx"
#include "mfem/general/communication.hpp"
#ifdef MFEM_USE_MPI
#include "mpi.h"
#endif /* MFEM_USE_MPI */

namespace mfem_mgis {

  template <typename Exception>
  inline void raise() {
    mgis::raise<Exception>();
  }  // end of raise

  template <typename Exception, typename... Args>
  inline void raise(Args&&... args) {
    mgis::raise<Exception>(std::forward<Args>(args)...);
  }  // end of raise

  /*!
   * \brief raise an exception if the argument is `true`.
   * \tparam Exception: type of the exception to be thrown.
   * \param[in] c: condition to be checked
   */
  template <typename Exception>
  void raise_if(const bool c) {
    if (c) {
      raise<Exception>();
    }
  }  // end of raise

  template <typename Exception, typename... Args>
  void raise_if(const bool c, Args&&... a) {
    if (c) {
      raise<Exception>(std::forward<Args>(a)...);
    }
  }  // end of raise

  inline std::ostream& getOutputStream() { return mfem::out; }

  inline std::ostream& getErrorStream() { return mfem::err; }

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONFIG_IXX */
