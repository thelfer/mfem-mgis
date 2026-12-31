/*!
 * \file   MFEMMGIS/DofCoordinates.hxx
 * \brief  this file declares the `DofCoordinates` structure and the
 * `makeDofCoordinates` function
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_DOFCOORDINATES_HXX
#define LIB_MFEM_MGIS_DOFCOORDINATES_HXX

#include "mfem/linalg/vector.hpp"

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"

namespace mfem {
// forward declaration
class FiniteElementCollection;
}  // namespace mfem

namespace mfem_mgis {

  /*!
   * \brief the coordinates of the degrees of freedom of a finite element
   * discretization
   *
   * Instances of this structure own a copy of the coordinates of the degrees
   * of freedom, gathered component-major: the j-th coordinate of the i-th
   * degree of freedom is stored at the position `j * ndofs + i`, where
   * `ndofs` is the number of degrees of freedom. The degrees of freedom of a
   * first-order discretization are the vertices of the mesh; the higher the
   * order of the discretization, the more degrees of freedom per element. The
   * coordinates are stored component-major whatever the ordering of the
   * degrees of freedom of the finite element space.
   */
  struct MFEM_MGIS_EXPORT DofCoordinates {
    //! coordinates of the degrees of freedom, stored component-major
    mfem::Vector coordinates;
    //! spatial dimension of the mesh
    mfem_mgis::size_type spatial_dim = 0;
  };

  /*!
   * \brief build the coordinates of the degrees of freedom defined on the
   * mesh discretization described by the given mesh discretization and finite
   * element collection
   * \param[in] md: mesh discretization
   * \param[in] fec: finite element collection
   *
   * \note the finite element collection determines the order of the
   * discretization: the coordinates of a first-order discretization are the
   * vertices of the mesh, while a higher-order discretization has additional
   * degrees of freedom per element
   * \note the coordinates are gathered from the node GridFunction owned by
   * the mesh when its space has the same order as the given collection;
   * otherwise the identity map is projected onto a finite element space built
   * from the mesh and the collection, which is exact for straight-sided
   * meshes
   */
  [[nodiscard]] MFEM_MGIS_EXPORT DofCoordinates makeDofCoordinates(
      const MeshDiscretization& md,
      const mfem::FiniteElementCollection& fec);

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_DOFCOORDINATES_HXX */
