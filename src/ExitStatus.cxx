/*!
 * \file   ExitStatus.cxx
 * \brief  This file implements the `ExitStatus` class
 * \author Thomas Helfer
 * \date   15/03/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/ExitStatus.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  void ExitStatus::synchronize(const MPI_Comm c) noexcept {
    MPI_Allreduce(MPI_IN_PLACE, &(this->status.value), 1, mpi_type<size_type>,
                  MPI_MAX, c);
  }  // end of synchronize

  ExitStatus synchronize(const ExitStatus s, const MPI_Comm c) noexcept {
    auto ns = s;
    ns.synchronize(c);
    return ns;
  }  // end of synchronize

#endif /* MFEM_USE_MPI */

}  // end of namespace mfem_mgis