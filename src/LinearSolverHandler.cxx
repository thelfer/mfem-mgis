/*!
 * \file   src/LinearSolverHandler.cxx
 * \brief  This file implements the `isInvalid` function for the
 * `LinearSolverHandler` class
 * \author Thomas Helfer
 * \date   20/01/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */
#include "MFEMMGIS/LinearSolverHandler.hxx"

namespace mfem_mgis {

  bool isInvalid(const LinearSolverHandler& s) noexcept {
    return isInvalid(s.linear_solver);
  }  // end of isInvalid

}  // end of namespace mfem_mgis
