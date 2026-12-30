/*!
 * \file   include/MFEMMGIS/Constraints/NormalConstraints.hxx
 * \brief  This file declares the `buildNormalConstraints` function
 * \date   17/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_NORMALCONSTRAINTS_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_NORMALCONSTRAINTS_HXX

#include <memory>
#include <vector>
#include <mfem/general/array.hpp>
#include <mfem/linalg/sparsemat.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief build the matrix computing the normal component of the unknowns at
   * the nodes of a set of boundaries.
   *
   * Each node has one row per boundary it belongs to. The row contains the
   * normal to this boundary, scaled by the size of the boundary elements and
   * averaged over the elements of the boundary sharing the node. If the
   * normals of two boundaries are parallel at a node, e.g. if a flat face is
   * split into several boundaries, a single row is kept. The rows associated
   * with the same node are contiguous and form a block.
   *
   * `mfem::BuildNormalConstraints` is not used because, up to the version 4.10
   * of MFEM, it:
   * - mixes the normals of the boundaries at the nodes shared by several
   *   boundaries,
   * - only considers the boundary elements of the current process. A node whose
   *   owner has no element of the boundary is not constrained, and the normals
   *   depend on the partition of the mesh,
   * - requires the boundaries to be sorted.
   *
   * \tparam parallel: boolean stating if the computations are parallel
   * \param[in] fespace: finite element space. The number of components must be
   * equal to the space dimension
   * \param[in] boundaries: identifiers of the boundaries, in any order
   * \param[out] row_starts: first row of each block, followed by the number of
   * rows
   * \return the matrix. Its columns are numbered in the true degrees of freedom
   * of the current process.
   * \note in parallel, this function must be called by all the processes. Each
   * process only holds the rows of the nodes that it owns.
   */
  template <bool parallel>
  [[nodiscard]] MFEM_MGIS_EXPORT std::unique_ptr<mfem::SparseMatrix>
  buildNormalConstraints(const FiniteElementSpace<parallel>& fespace,
                         std::vector<size_type> boundaries,
                         mfem::Array<int>& row_starts);

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_NORMALCONSTRAINTS_HXX */
