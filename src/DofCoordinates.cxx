/*!
 * \file   src/DofCoordinates.cxx
 * \brief  This file implements the `makeDofCoordinates` function
 * \author Thomas Helfer
 * \date   29/12/2026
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
      // the mesh owns a node GridFunction when its geometry is described by
      // a vector finite element: its values are the exact positions of the
      // geometric nodes. When the order of its space matches the order of
      // the given collection, these nodes are the degrees of freedom of the
      // problem and the GridFunction is used as the source of the
      // coordinates
      const auto* nodes = mesh->GetNodes();
      if (nodes != nullptr &&
          nodes->FESpace()->GetMaxElementOrder() == fec.GetOrder()) {
        const auto& values = nodes->GetTrueVector();
        const auto ordering = nodes->FESpace()->GetOrdering();
        const auto n = static_cast<mfem_mgis::size_type>(values.Size() / dim);
        // the coordinates are gathered component-major, whatever the ordering
        // of the node space
        mfem::Vector coordinates;
        coordinates.SetSize(n * dim);
        for (mfem_mgis::size_type i = 0; i != n; ++i) {
          for (mfem_mgis::size_type j = 0; j != dim; ++j) {
            const auto k =
                (ordering == mfem::Ordering::byNODES)
                    ? static_cast<int>(j) * static_cast<int>(n) +
                          static_cast<int>(i)
                    : static_cast<int>(i) * static_cast<int>(dim) +
                          static_cast<int>(j);
            coordinates(static_cast<int>(j) * static_cast<int>(n) +
                        static_cast<int>(i)) = values(k);
          }
        }
        return DofCoordinates{std::move(coordinates),
                              static_cast<mfem_mgis::size_type>(dim)};
      }
      // the mesh has no node GridFunction matching the collection, e.g. for
      // a straight-sided mesh: the coordinates of the degrees of freedom are
      // obtained by projecting the identity map onto a temporary vector
      // finite element space sharing the mesh and the collection. The
      // projection is exact as long as the mesh is straight-sided, since the
      // identity map belongs to the polynomial space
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