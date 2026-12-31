/*!
 * \file   src/DofCoordinates.cxx
 * \brief  This file implements the `makeDofCoordinates` function
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "mfem/fem/fespace.hpp"
#include "mfem/fem/gridfunc.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#include "mfem/fem/pgridfunc.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/linalg/vector.hpp"

#include "MFEMMGIS/DofCoordinates.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"

namespace mfem_mgis {

  /* anonymous namespace: the file-local entities are templates, which
   * cannot be marked static as mandated by the coding guidelines */
  namespace {

    template <bool parallel>
    [[nodiscard]] DofCoordinates gatherDofCoordinates(
        const MeshDiscretization& md,
        const mfem::FiniteElementCollection& fec) {
      auto mesh = md.getMutableMeshPointer<parallel>();
      const auto dim = mesh->SpaceDimension();
      // the coordinates of the degrees of freedom are obtained by
      // interpolating the geometry of the mesh in a temporary vector finite
      // element space sharing the mesh and the collection. The nodes of the
      // mesh are not used directly, even if their order matches the one of the
      // collection: they may be discontinuous, as in the meshes read by MFEM
      // from the Gmsh format, and be numbered differently
      FiniteElementSpace<parallel> tmp_fes(
          mesh.get(), &fec, dim, mfem::Ordering::byNODES);
      GridFunction<parallel> gf(&tmp_fes);
      mesh->GetNodes(gf);
      return DofCoordinates{gf.GetTrueVector(),
                            static_cast<mfem_mgis::size_type>(dim)};
    }  // end of gatherDofCoordinates

  }  // namespace

  DofCoordinates makeDofCoordinates(
      const MeshDiscretization& md, const mfem::FiniteElementCollection& fec) {
    if (md.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return gatherDofCoordinates<true>(md, fec);
#else   /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif  /* MFEM_USE_MPI */
    }
    return gatherDofCoordinates<false>(md, fec);
  }  // end of makeDofCoordinates

}  // namespace mfem_mgis