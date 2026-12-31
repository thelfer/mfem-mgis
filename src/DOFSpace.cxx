/*!
 * \file   src/DOFSpace.cxx
 * \brief  This file implements the `DOFSpace` class
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <vector>
#include "MFEMMGIS/DOFSpace.hxx"

namespace mfem_mgis {

  /* anonymous namespace: the file-local entities are templates, which
   * cannot be marked static as mandated by the coding guidelines */
  namespace {

    template <bool parallel>
    std::vector<std::vector<size_type>> buildCellsOnMaterial(
        const FiniteElementSpace<parallel>& fespace,
        const size_type mid,
        std::vector<size_type>& elements) {
      // the cells are the elements belonging to the material
      std::vector<size_type> material_elements;
      for (size_type e = 0; e != fespace.GetNE(); ++e) {
        if (fespace.GetAttribute(e) == mid) {
          material_elements.push_back(e);
        }
      }
      elements = std::move(material_elements);
      std::vector<std::vector<size_type>> cells(elements.size());
      // the points are the scalar degrees of freedom of these elements. A
      // degree of freedom shared by several elements of the material is
      // associated with the first one. The elements of the other materials are
      // not considered: a degree of freedom of an interface belongs to the
      // spaces defined on each material
      std::vector<bool> treated(fespace.GetNDofs(), false);
      mfem::Array<int> dofs;
      for (size_type i = 0; i != elements.size(); ++i) {
        fespace.GetElementDofs(elements[i], dofs);
        for (const auto dof : dofs) {
          const auto d = dof >= 0 ? dof : -1 - dof;
          if (!treated[d]) {
            treated[d] = true;
            cells[i].push_back(d);
          }
        }
        std::sort(cells[i].begin(), cells[i].end());
      }
      return cells;
    }  // end of buildCellsOnMaterial

    template <bool parallel>
    std::vector<std::vector<size_type>> buildCellsOnBoundary(
        const FiniteElementSpace<parallel>& fespace, const size_type bid) {
      // the space is made of a single cell
      mfem::Array<size_type> markers(fespace.GetMesh()->bdr_attributes.Max());
      markers = 0;
      markers[bid - 1] = 1;
      mfem::Array<int> dofs;
      // the points are the scalar true degrees of freedom: the ordering of the
      // points is the same for all the components, see the class documentation
      fespace.GetEssentialTrueDofs(markers, dofs, 0);
      std::vector<std::vector<size_type>> cells(1);
      cells[0].reserve(dofs.Size());
      // the points are independent of the ordering of the components: with the
      // `byVDIM` ordering, the first component of the node `n` is `n * vdim`
      const auto stride = fespace.GetOrdering() == mfem::Ordering::byVDIM
                              ? fespace.GetVDim()
                              : 1;
      for (int i = 0; i != dofs.Size(); ++i) {
        cells[0].push_back(dofs[i] / stride);
      }
      return cells;
    }  // end of buildCellsOnBoundary

  }  // namespace

  DOFSpace::DOFSpace(const FiniteElementDiscretization& fed,
                     const LocationIdentifier& l)
      : finite_element_discretization(fed), location(l) {
    this->initialize();
  }  // end of DOFSpace

  void DOFSpace::initialize() {
    if (isValid(this->location.material_identifier)) {
      const auto mid = this->location.material_identifier->id;
      if (this->finite_element_discretization.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        this->cells = buildCellsOnMaterial<true>(
            this->finite_element_discretization.getFiniteElementSpace<true>(), mid, this->elements);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        this->cells = buildCellsOnMaterial<false>(
            this->finite_element_discretization.getFiniteElementSpace<false>(), mid, this->elements);
      }
    } else if (isValid(this->location.boundary_identifier)) {
      const auto bid = this->location.boundary_identifier->id;
      if (this->finite_element_discretization.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        this->cells = buildCellsOnBoundary<true>(
            this->finite_element_discretization.getFiniteElementSpace<true>(), bid);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        this->cells = buildCellsOnBoundary<false>(
            this->finite_element_discretization.getFiniteElementSpace<false>(), bid);
      }
    } else {
      raise("DOFSpace::DOFSpace: invalid location identifier");
    }
    for (const auto& c : this->cells) {
      this->space_size += static_cast<size_type>(c.size());
    }
  }  // end of initialize

  const FiniteElementDiscretization&
  DOFSpace::getFiniteElementDiscretization() const noexcept {
    return this->finite_element_discretization;
  }  // end of getFiniteElementDiscretization

  const LocationIdentifier& DOFSpace::getLocationIdentifier() const noexcept {
    return this->location;
  }  // end of getLocationIdentifier

  bool DOFSpace::isDefinedOnAMaterial() const noexcept {
    return isValid(this->location.material_identifier);
  }  // end of isDefinedOnAMaterial

  bool DOFSpace::isDefinedOnABoundary() const noexcept {
    return isValid(this->location.boundary_identifier);
  }  // end of isDefinedOnABoundary

  size_type DOFSpace::getNumberOfCells() const noexcept {
    return static_cast<size_type>(this->cells.size());
  }  // end of getNumberOfCells

  size_type DOFSpace::getNumberOfPoints(const size_type c) const {
    if (c < 0 || c >= this->getNumberOfCells()) {
      raise("DOFSpace::getNumberOfPoints: invalid cell index (" +
            std::to_string(c) + ")");
    }
    return static_cast<size_type>(this->cells[c].size());
  }  // end of getNumberOfPoints

  size_type DOFSpace::getSpaceSize() const noexcept {
    return this->space_size;
  }  // end of getSpaceSize

  std::span<const size_type> DOFSpace::getCellPoints(const size_type c) const {
    if (c < 0 || c >= this->getNumberOfCells()) {
      raise("DOFSpace::getCellPoints: invalid cell index (" +
            std::to_string(c) + ")");
    }
    return std::span<const size_type>(this->cells[c]);
  }  // end of getCellPoints

  std::optional<size_type> DOFSpace::getElementIndex(
      const size_type c) const noexcept {
    if (!this->isDefinedOnAMaterial()) {
      return {};
    }
    if (c < 0 || c >= this->getNumberOfCells()) {
      return {};
    }
    return this->elements[c];
  }  // end of getElementIndex

  DOFSpace::~DOFSpace() = default;

  size_type getSpaceSize(const DOFSpace& s) {
    return s.getSpaceSize();
  }  // end of getSpaceSize

  bool areEquivalent(const DOFSpace& s1, const DOFSpace& s2) {
    return static_cast<const MeshDiscretization&>(
               s1.getFiniteElementDiscretization()) ==
               static_cast<const MeshDiscretization&>(
                   s2.getFiniteElementDiscretization()) &&
           s1.getLocationIdentifier() == s2.getLocationIdentifier();
  }  // end of areEquivalent

  size_type getNumberOfCells(const DOFSpace& s) {
    return s.getNumberOfCells();
  }  // end of getNumberOfCells

  size_type getNumberOfQuadraturePoints(const DOFSpace& s,
                                        const size_type c) {
    return s.getNumberOfPoints(c);
  }  // end of getNumberOfQuadraturePoints

}  // namespace mfem_mgis