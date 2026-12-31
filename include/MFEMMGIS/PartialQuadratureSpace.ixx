/*!
 * \file   include/MFEMMGIS/PartialQuadratureSpace.ixx
 * \brief  This file implements the inline methods of the
 * `PartialQuadratureSpace` class
 * \author Thomas Helfer
 * \date   14/02/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PARTIALQUADRATURESPACE_IXX
#define LIB_MFEM_MGIS_PARTIALQUADRATURESPACE_IXX

namespace mfem_mgis::internals {

  inline size_type PartialQuadratureSpaceImplementation::getNumberOfElements()
      const noexcept {
    return this->offsets.size();
  }  // end of getNumberOfElements

  inline size_type
  PartialQuadratureSpaceImplementation::getNumberOfIntegrationPoints()
      const noexcept {
    return this->ng;
  }  // end of getNumberOfIntegrationPoints

  inline LocationIdentifier PartialQuadratureSpaceImplementation::getLocation()
      const noexcept {
    return this->location;
  }  // end of getLocation

  inline std::optional<Hypothesis>
  PartialQuadratureSpaceImplementation::getHypothesis() const noexcept {
    return this->hypothesis;
  }  // end of getHypothesis

  template <bool parallel>
  OptionalReference<const Mesh<parallel>>
  PartialQuadratureSpaceImplementation::getMesh(Context& ctx) const noexcept {
    if constexpr (parallel) {
      return this->getParallelMesh(ctx);
    } else {
      return this->getSequentialMesh(ctx);
    }
  }  // end of getMesh

  template <bool parallel>
  OptionalReference<const FiniteElementSpace<parallel>>
  PartialQuadratureSpaceImplementation::getFiniteElementSpace(
      Context& ctx) const noexcept {
    if constexpr (parallel) {
      return this->getParallelFiniteElementSpace(ctx);
    } else {
      return this->getSequentialFiniteElementSpace(ctx);
    }
  }  // end of getFiniteElementSpace

  inline const std::unordered_map<size_type, size_type>&
  PartialQuadratureSpaceImplementation::getOffsets() const noexcept {
    return this->offsets;
  }  // end of getOffsets

  inline size_type PartialQuadratureSpaceImplementation::getOffset(
      const size_type i) const {
    const auto p = this->offsets.find(i);
    if (p == this->offsets.end()) {
      PartialQuadratureSpaceImplementation::treatInvalidElementIndex(
          this->location, i);
    }
    return p->second;
  }  // end of getOffset

  inline std::optional<size_type>
  PartialQuadratureSpaceImplementation::getOffset(Context& ctx,
                                                  const size_type i)
      const noexcept {
    const auto p = this->offsets.find(i);
    if (p == this->offsets.end()) {
      return ctx.registerErrorMessage("invalid element index '" +
                                      std::to_string(i) + "'");
    }
    return p->second;
  }  // end of getOffset

  inline size_type
  PartialQuadratureSpaceImplementation::getNumberOfQuadraturePoints(
      const size_type e) const {
    const auto p = this->number_of_quadrature_points.find(e);
    if (p == this->number_of_quadrature_points.end()) {
      PartialQuadratureSpaceImplementation::treatInvalidElementIndex(
          this->location, e);
    }
    return p->second;
  }  // end of getNumberOfQuadraturePoints

}  // end of namespace mfem_mgis::internals

namespace mfem_mgis {

  template <bool parallel>
  OptionalReference<const Mesh<parallel>> PartialQuadratureSpace::getMesh(
      Context& ctx) const noexcept {
    return this->pimpl->template getMesh<parallel>(ctx);
  }  // end of getMesh

  template <bool parallel>
  OptionalReference<const FiniteElementSpace<parallel>>
  PartialQuadratureSpace::getFiniteElementSpace(Context& ctx) const noexcept {
    return this->pimpl->template getFiniteElementSpace<parallel>(ctx);
  }  // end of getFiniteElementSpace

  inline bool PartialQuadratureSpace::operator==(
      const PartialQuadratureSpace& rhs) const noexcept {
    return this->pimpl.get() == rhs.pimpl.get();
  }  // end of operator==

  inline bool PartialQuadratureSpace::operator!=(
      const PartialQuadratureSpace& rhs) const noexcept {
    return this->pimpl.get() != rhs.pimpl.get();
  }  // end of operator!=

  inline std::optional<Hypothesis> PartialQuadratureSpace::getHypothesis()
      const noexcept {
    return this->pimpl->getHypothesis();
  }  // end of getHypothesis

  inline size_type getSpaceSize(const PartialQuadratureSpace& s) {
    return s.getNumberOfIntegrationPoints();
  }  // end of getSpaceSize

  inline size_type getNumberOfElements(const PartialQuadratureSpace& s) {
    return s.getNumberOfIntegrationPoints();
  }  // end of getNumberOfElements

  inline size_type getNumberOfCells(const PartialQuadratureSpace& s) {
    return s.getNumberOfElements();
  }  // end of getNumberOfCells

  inline size_type getNumberOfQuadraturePoints(const PartialQuadratureSpace& s,
                                               const size_type e) {
    return s.getNumberOfQuadraturePoints(e);
  }

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_PARTIALQUADRATURESPACE_IXX */
