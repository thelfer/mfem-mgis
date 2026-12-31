/*!
 * \file   src/PartialQuadratureSpace.cxx
 * \brief  This file implements the `PartialQuadratureSpace` class
 * \author Thomas Helfer
 * \date   8/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <iterator>
#include <algorithm>
#include <array>
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/eltrans.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"

namespace mfem_mgis::internals {

  template <bool parallel>
  static size_type buildPartialQuadratureSpaceOffsetsOnElements(
      std::unordered_map<size_type, size_type>& offsets,
      std::unordered_map<size_type, size_type>& number_of_quadrature_points,
      const FiniteElementSpace<parallel>& fespace,
      const size_type mid,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>&
          integration_rule_selector) {
    auto ng = size_type{};
    for (size_type i = 0; i != fespace.GetNE(); ++i) {
      if (fespace.GetAttribute(i) != mid) {
        continue;
      }
      const auto& fe = *(fespace.GetFE(i));
      const auto& tr = *(fespace.GetElementTransformation(i));
      offsets[i] = ng;
      const auto& ir = integration_rule_selector(fe, tr);
      const auto lng = ir.GetNPoints();
      ng += lng;
      number_of_quadrature_points[i] = lng;
    }
    return ng;
  }  // end of buildPartialQuadratureSpaceOffsetsOnElements

  template <bool parallel>
  static size_type buildPartialQuadratureSpaceOffsetsOnBoundaryElements(
      std::unordered_map<size_type, size_type>& offsets,
      std::unordered_map<size_type, size_type>& number_of_quadrature_points,
      const FiniteElementSpace<parallel>& fespace,
      const size_type bid,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>&
          integration_rule_selector) {
    auto ng = size_type{};
    for (size_type i = 0; i != fespace.GetNBE(); ++i) {
      if (fespace.GetBdrAttribute(i) != bid) {
        continue;
      }
      const auto& fe = *(fespace.GetBE(i));
      const auto& tr = *(fespace.GetBdrElementTransformation(i));
      offsets[i] = ng;
      const auto& ir = integration_rule_selector(fe, tr);
      const auto lng = ir.GetNPoints();
      ng += lng;
      number_of_quadrature_points[i] = lng;
    }
    return ng;
  }  // end of buildPartialQuadratureSpaceOffsetsOnBoundaryElements

  void PartialQuadratureSpaceImplementation::treatInvalidElementIndex(
      const LocationIdentifier l, const size_type i) {
    ::mfem_mgis::abort(
        "PartialQuadratureSpaceImplementation::getOffset: "
        "invalid element index '" +
        std::to_string(i) + "' for " + getLocationDescription(l));
  }  // end of treatInvalidElementIndex

#ifdef MFEM_USE_MPI
  [[nodiscard]] static const FiniteElementSpace<true>*
  initializeParallelFiniteElementSpace(
      const FiniteElementDiscretization& fed) noexcept {
    if (!fed.describesAParallelComputation()) {
      return nullptr;
    }
    return &(fed.getFiniteElementSpace<true>());
  }    // end of initializeParallelFiniteElementSpace
#endif /* MFEM_USE_MPI */

  [[nodiscard]] static const FiniteElementSpace<false>*
  initializeSequentialFiniteElementSpace(
      const FiniteElementDiscretization& fed) noexcept {
    if (fed.describesAParallelComputation()) {
      return nullptr;
    }
    return &(fed.getFiniteElementSpace<false>());
  }  // end of initializeSequentialFiniteElementSpace

  PartialQuadratureSpaceImplementation::PartialQuadratureSpaceImplementation(
      const FiniteElementDiscretization& fed,
      const LocationIdentifier& l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : fe_discretization(fed),
#ifdef MFEM_USE_MPI
        parallel_fespace(initializeParallelFiniteElementSpace(fed)),
        sequential_fespace(initializeSequentialFiniteElementSpace(fed)),
#else  /* MFEM_USE_MPI */
        sequential_fespace(initializeSequentialFiniteElementSpace(fed)),
#endif /* MFEM_USE_MPI */
        integration_rule_selector(irs),
        location(l),
        hypothesis(h) {
#ifdef MFEM_USE_MPI
    if (this->parallel_fespace != nullptr) {
      this->initialize<true>(throwing);
    } else {
      this->initialize<false>(throwing);
    }
#else
    this->initialize<false>(throwing);
#endif
  }  // end of PartialQuadratureSpace

#ifdef MFEM_USE_MPI
  PartialQuadratureSpaceImplementation::PartialQuadratureSpaceImplementation(
      const FiniteElementDiscretization& fed,
      const FiniteElementSpace<true>& fespace,
      const LocationIdentifier l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : fe_discretization(fed),
        parallel_fespace(&fespace),
        integration_rule_selector(irs),
        location(l),
        hypothesis(h) {
    this->initialize<true>(throwing);
  }    // end of PartialQuadratureSpace
#endif /* MFEM_USE_MPI */

  PartialQuadratureSpaceImplementation::PartialQuadratureSpaceImplementation(
      const FiniteElementDiscretization& fed,
      const FiniteElementSpace<false>& fespace,
      const LocationIdentifier l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : fe_discretization(fed),
        sequential_fespace(&fespace),
        integration_rule_selector(irs),
        location(l),
        hypothesis(h) {
    this->initialize<false>(throwing);
  }  // end of PartialQuadratureSpace

  template <bool parallel>
  void PartialQuadratureSpaceImplementation::initialize(attributes::Throwing) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    if (!(this->integration_rule_selector)) {
      raise("invalid quadrature rule selector");
    }
    auto fespaces_manager =
        this->fe_discretization.getFiniteElementSpacesManager();
    // mesh
    const auto& mesh = [this]() -> const Mesh<parallel>& {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return *(this->parallel_fespace->GetParMesh());
      } else {
        return *(this->sequential_fespace->GetMesh());
      }
#else  /* MFEM_USE_MPI */
      return *(this->sequential_fespace->GetMesh());
#endif /* MFEM_USE_MPI */
    }();
    // finite element space
    const auto& fespace = [this]() -> const FiniteElementSpace<parallel>& {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return *(this->parallel_fespace);
      } else {
        return *(this->sequential_fespace);
      }
#else  /* MFEM_USE_MPI */
      return *(this->sequential_fespace);
#endif /* MFEM_USE_MPI */
    }();
    if (!fespaces_manager.manages(fespace)) {
      raise(
          "the given finite element space is not managed "
          "by the given finite element discretization");
    }
    const auto is_mesh_defined_on_boundary =
        this->fe_discretization.isDefinedOnBoundaries(ctx, mesh) | or_raise;
    if (isValid(this->location.material_identifier)) {
      const auto mid = this->location.material_identifier->id;
      if (is_mesh_defined_on_boundary) {
        raise(
            "the finite element space is defined on boundaries, but the "
            "location of the quadrature space refers to a material");
      }
      const auto& attributes = mesh.attributes;
      if (attributes.Find(mid) == -1) {
        raise("invalid material identifier (" + std::to_string(mid) + ")");
      }
      this->ng = buildPartialQuadratureSpaceOffsetsOnElements<parallel>(
          this->offsets, this->number_of_quadrature_points, fespace, mid,
          this->integration_rule_selector);
      return;
    }
    if (isInvalid(this->location.boundary_identifier)) {
      raise("invalid location identifier");
    }
    const auto bid = this->location.boundary_identifier->id;
    if (is_mesh_defined_on_boundary) {
      const auto& attributes = mesh.attributes;
      if (attributes.Find(bid) == -1) {
        raise("invalid boundary identifier (" + std::to_string(bid) + ")");
      }
      this->ng = buildPartialQuadratureSpaceOffsetsOnElements<parallel>(
          this->offsets, this->number_of_quadrature_points, fespace, bid,
          this->integration_rule_selector);
    } else {
      const auto& attributes = mesh.bdr_attributes;
      if (attributes.Find(bid) == -1) {
        raise("invalid boundary identifier (" + std::to_string(bid) + ")");
      }
      this->ng = buildPartialQuadratureSpaceOffsetsOnBoundaryElements<parallel>(
          this->offsets, this->number_of_quadrature_points, fespace, bid,
          this->integration_rule_selector);
    }
  }  // end of initialize

  const mfem::IntegrationRule&
  PartialQuadratureSpaceImplementation::getIntegrationRule(
      const mfem::FiniteElement& e,
      const mfem::ElementTransformation& tr) const noexcept {
    return this->integration_rule_selector(e, tr);
  }  // end of getIntegrationRule

  std::string PartialQuadratureSpaceImplementation::getLocationName()
      const noexcept {
    return getLocationDescription(this->getMeshDiscretization(),
                                  this->location);
  }  // end of getLocationName

  const MeshDiscretization&
  PartialQuadratureSpaceImplementation::getMeshDiscretization() const noexcept {
    return static_cast<const MeshDiscretization&>(this->fe_discretization);
  }  // end of getMeshDiscretization

  const FiniteElementDiscretization&
  PartialQuadratureSpaceImplementation::getFiniteElementDiscretization()
      const noexcept {
    return this->fe_discretization;
  }  // end of getFiniteElementDiscretization

  OptionalReference<const Mesh<true>>
  PartialQuadratureSpaceImplementation::getParallelMesh(
      Context& ctx) const noexcept {
#ifdef MFEM_USE_MPI
    auto ofes = this->getParallelFiniteElementSpace(ctx);
    if (isInvalid(ofes)) {
      return {};
    }
    return {ofes->GetParMesh()};
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of getParallelMesh

  OptionalReference<const Mesh<false>>
  PartialQuadratureSpaceImplementation::getSequentialMesh(
      Context& ctx) const noexcept {
    auto ofes = this->getSequentialFiniteElementSpace(ctx);
    if (isInvalid(ofes)) {
      return {};
    }
    return {ofes->GetMesh()};
  }  // end of getSequentialMesh

  OptionalReference<const FiniteElementSpace<true>>
  PartialQuadratureSpaceImplementation::getParallelFiniteElementSpace(
      Context& ctx) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->parallel_fespace == nullptr) {
      return ctx.registerErrorMessage(
          "the partial quadrature space is not built on a parallel mesh");
    }
    return {this->parallel_fespace};
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of getParallelFiniteElementSpace

  OptionalReference<const FiniteElementSpace<false>>
  PartialQuadratureSpaceImplementation::getSequentialFiniteElementSpace(
      Context& ctx) const noexcept {
    if (this->sequential_fespace == nullptr) {
      return ctx.registerErrorMessage(
          "the partial quadrature space is not built on a sequential mesh");
    }
    return {this->sequential_fespace};
  }  // end of getSequentialFiniteElementSpace

  bool PartialQuadratureSpaceImplementation::isDefinedOnAMaterial()
      const noexcept {
    return isValid(this->location.material_identifier);
  }  // end of isDefinedOnAMaterial

  bool PartialQuadratureSpaceImplementation::isDefinedOnABoundary()
      const noexcept {
    return isValid(this->location.boundary_identifier);
  }  // end of isDefinedOnABoundary

  std::optional<size_type>
  PartialQuadratureSpaceImplementation::getNumberOfQuadraturePoints(
      Context& ctx, const size_type e) const noexcept {
    const auto p = this->number_of_quadrature_points.find(e);
    if (p == this->number_of_quadrature_points.end()) {
      return ctx.registerErrorMessage("invalid element index '" +
                                      std::to_string(e) + "'");
    }
    return p->second;
  }  // end of getNumberOfQuadraturePoints

  bool PartialQuadratureSpaceImplementation::shallUseBoundaryElementsAPI()
      const noexcept {
    if (isValid(this->location.material_identifier)) {
      return false;
    }
    //
    auto ctx = Context{};
    // the method below can't fail, so abort will never be called
    auto or_abort = ctx.getFatalFailureHandler();
#ifdef MFEM_USE_MPI
    if (this->parallel_fespace != nullptr) {
      const auto& mesh = *(this->parallel_fespace->GetParMesh());
      return this->fe_discretization.isDefinedOnMaterials(ctx, mesh) | or_abort;
    }
#endif /* MFEM_USE_MPI */
    const auto& mesh = *(this->sequential_fespace->GetMesh());
    return this->fe_discretization.isDefinedOnMaterials(ctx, mesh) | or_abort;
  }  // end of shallUseBoundaryElementsAPI

  PartialQuadratureSpaceImplementation::
      ~PartialQuadratureSpaceImplementation() = default;

}  // end of namespace mfem_mgis::internals

namespace mfem_mgis {

  PartialQuadratureSpace::PartialQuadratureSpace(
      const FiniteElementDiscretization& fed,
      const LocationIdentifier& l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : pimpl(std::make_shared<
              ::mfem_mgis::internals::PartialQuadratureSpaceImplementation>(
            fed, l, irs, h)) {
  }  // end of PartialQuadratureSpace::PartialQuadratureSpace

#ifdef MFEM_USE_MPI

  PartialQuadratureSpace::PartialQuadratureSpace(
      const FiniteElementDiscretization& fed,
      const FiniteElementSpace<true>& fespace,
      const LocationIdentifier l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : pimpl(std::make_shared<
              ::mfem_mgis::internals::PartialQuadratureSpaceImplementation>(
            fed, fespace, l, irs, h)) {
  }  // end of PartialQuadratureSpace::PartialQuadratureSpace

#endif /* MFEM_USE_MPI */

  PartialQuadratureSpace::PartialQuadratureSpace(
      const FiniteElementDiscretization& fed,
      const FiniteElementSpace<false>& fespace,
      const LocationIdentifier l,
      const std::function<const mfem::IntegrationRule&(
          const mfem::FiniteElement&, const mfem::ElementTransformation&)>& irs,
      const std::optional<Hypothesis> h)
      : pimpl(std::make_shared<
              ::mfem_mgis::internals::PartialQuadratureSpaceImplementation>(
            fed, fespace, l, irs, h)) {
  }  // end of PartialQuadratureSpace::PartialQuadratureSpace

  std::string PartialQuadratureSpace::getLocationName() const noexcept {
    return this->pimpl->getLocationName();
  }  // end of getLocationName

  bool PartialQuadratureSpace::isDefinedOnAMaterial() const noexcept {
    return this->pimpl->isDefinedOnAMaterial();
  }  // end of isDefinedOnAMaterial

  bool PartialQuadratureSpace::isDefinedOnABoundary() const noexcept {
    return this->pimpl->isDefinedOnABoundary();
  }  // end of isDefinedOnABoundary

  const MeshDiscretization& PartialQuadratureSpace::getMeshDiscretization()
      const noexcept {
    return this->pimpl->getMeshDiscretization();
  }  // end of getMeshDiscretization

  const FiniteElementDiscretization&
  PartialQuadratureSpace::getFiniteElementDiscretization() const noexcept {
    return this->pimpl->getFiniteElementDiscretization();
  }  // end of getFiniteElementDiscretization

  bool PartialQuadratureSpace::shallUseBoundaryElementsAPI() const noexcept {
    return this->pimpl->shallUseBoundaryElementsAPI();
  }  // end of shallUseBoundaryElementsAPI

  const mfem::IntegrationRule& PartialQuadratureSpace::getIntegrationRule(
      const mfem::FiniteElement& e,
      const mfem::ElementTransformation& tr) const noexcept {
    return this->pimpl->getIntegrationRule(e, tr);
  }  // end of getIntegrationRule

  size_type PartialQuadratureSpace::getNumberOfElements() const noexcept {
    return this->pimpl->getNumberOfElements();
  }  // end of getNumberOfElements

  size_type PartialQuadratureSpace::getNumberOfIntegrationPoints()
      const noexcept {
    return this->pimpl->getNumberOfIntegrationPoints();
  }  // end of getNumberOfIntegrationPoints

  size_type PartialQuadratureSpace::getNumberOfQuadraturePoints(
      const size_type e) const {
    return this->pimpl->getNumberOfQuadraturePoints(e);
  }  // end of getNumberOfQuadraturePoints

  std::optional<size_type> PartialQuadratureSpace::getNumberOfQuadraturePoints(
      Context& ctx, const size_type e) const noexcept {
    return this->pimpl->getNumberOfQuadraturePoints(ctx, e);
  }  // end of getNumberOfQuadraturePoints

  const std::unordered_map<size_type, size_type>&
  PartialQuadratureSpace::getOffsets() const noexcept {
    return this->pimpl->getOffsets();
  }  // end of getOffsets

  size_type PartialQuadratureSpace::getOffset(const size_type i) const {
    return this->pimpl->getOffset(i);
  }  // end of getOffset

  std::optional<size_type> PartialQuadratureSpace::getOffset(
      Context& ctx, const size_type i) const noexcept {
    return this->pimpl->getOffset(ctx, i);
  }  // end of getOffset

  LocationIdentifier PartialQuadratureSpace::getLocation() const noexcept {
    return this->pimpl->getLocation();
  }  // end of getLocation

  real PartialQuadratureSpace::getIntegrationPointWeight(
      mfem::ElementTransformation& tr,
      const mfem::IntegrationPoint& ip) const noexcept {
    if (isAxisymmetrical(*this)) {
      // The domain of definition of the behaviour is a solid of revolution
      // whose axis is the z axis: the volume measure is
      // \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S \f$, where \f$ r \f$ is the
      // radius of the integration point, i.e. the first coordinate of its
      // physical position
      return getCircumference(getRadius(tr, ip)) * ip.weight * tr.Weight();
    }
    return ip.weight * tr.Weight();
  }  // end of PartialQuadratureSpace::getIntegrationPointWeight

  std::shared_ptr<
      const ::mfem_mgis::internals::PartialQuadratureSpaceImplementation>
  PartialQuadratureSpace::getImplementation() const noexcept {
    return this->pimpl;
  }  // end of getImplementation

  PartialQuadratureSpace::~PartialQuadratureSpace() = default;

  template <bool parallel>
  [[nodiscard]] static std::map<mfem::Geometry::Type, size_type>
  getNumberOfElementsByGeometricElementType(
      const PartialQuadratureSpace& s) noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    const auto& mesh = s.getMesh<parallel>(ctx) | or_die;
    auto emapping = std::map<mfem::Geometry::Type, size_type>{};
    if (s.shallUseBoundaryElementsAPI()) {
      for (const auto [e, o] : s.getOffsets()) {
        const auto gtype = mesh.GetBdrElementGeometry(e);
        ++(emapping[gtype]);
      }
    } else {
      for (const auto [e, o] : s.getOffsets()) {
        const auto gtype = mesh.GetElementGeometry(e);
        ++(emapping[gtype]);
      }
    }
    return emapping;
  }  // end of getNumberOfElementsByGeometricElementType

  template <bool parallel>
  [[nodiscard]] static std::optional<std::map<mfem::Geometry::Type, size_type>>
  getNumberOfQuadraturePointsByGeometricElementType(
      Context& ctx, const PartialQuadratureSpace& s) noexcept {
    const auto& omesh = s.getMesh<parallel>(ctx);
    if (isInvalid(omesh)) {
      return {};
    }
    auto qmapping = std::map<mfem::Geometry::Type, size_type>{};
    const auto use_boundary_api = s.shallUseBoundaryElementsAPI();
    for (const auto [e, o] : s.getOffsets()) {
      const auto gtype = [use_boundary_api, &omesh, &e] {
        if (use_boundary_api) {
          return omesh->GetBdrElementGeometry(e);
        }
        return omesh->GetElementGeometry(e);
      }();
      if (qmapping.contains(gtype)) {
        continue;
      }
      const auto on = s.getNumberOfQuadraturePoints(ctx, e);
      if (isInvalid(on)) {
        return {};
      }
      qmapping.insert({gtype, *on});
    }
    return qmapping;
  }  // end of getNumberOfQuadraturePointsByGeometricElementType

  std::optional<PartialQuadratureSpaceInformation> getLocalInformation(
      Context& ctx, const PartialQuadratureSpace& s) noexcept {
    const auto& fed = s.getFiniteElementDiscretization();
    auto info = PartialQuadratureSpaceInformation{};
    const auto l = s.getLocation();
    if (isValid(l)) {
      info.identifier = isValid(l.material_identifier)
                            ? l.material_identifier->id
                            : l.boundary_identifier->id;
    } else {
      info.identifier = 0;
    }
    info.name = s.getLocationName();
    info.number_of_cells = getNumberOfCells(s);
    info.number_of_quadrature_points = getNumberOfElements(s);
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      info.number_of_cells_by_geometric_type =
          getNumberOfElementsByGeometricElementType<true>(s);
      const auto oqmapping =
          getNumberOfQuadraturePointsByGeometricElementType<true>(ctx, s);
      if (isInvalid(oqmapping)) {
        return {};
      }
      info.number_of_quadrature_points_by_geometric_type = *oqmapping;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    } else {
      info.number_of_cells_by_geometric_type =
          getNumberOfElementsByGeometricElementType<false>(s);
      const auto oqmapping =
          getNumberOfQuadraturePointsByGeometricElementType<false>(ctx, s);
      if (isInvalid(oqmapping)) {
        return {};
      }
      info.number_of_quadrature_points_by_geometric_type = *oqmapping;
    }
#ifdef MFEM_USE_MPI
    info.communicator = getMPICommunicator(fed);
#endif /* MFEM_USE_MPI */
    return info;
  }  // end of getLocalInformation

  std::optional<PartialQuadratureSpaceInformation> getInformation(
      Context& ctx, const PartialQuadratureSpace& s) noexcept {
    const auto linfo = getLocalInformation(ctx, s);
    const auto& fed = s.getFiniteElementDiscretization();
    if (!isValidOnAllProcesses(fed, linfo)) {
      return {};
    }
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return synchronize(ctx, *linfo);
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return linfo;
  }  // end of getInformation

  [[nodiscard]] static std::optional<std::string_view> to_string(
      Context& ctx, const mfem::Geometry::Type t) noexcept {
    if (t == mfem::Geometry::INVALID) {
      return ctx.registerErrorMessage("invalid geometric type");
    } else if (t == mfem::Geometry::POINT) {
      return "POINT";
    } else if (t == mfem::Geometry::SEGMENT) {
      return "SEGMENT";
    } else if (t == mfem::Geometry::TRIANGLE) {
      return "TRIANGLE";
    } else if (t == mfem::Geometry::SQUARE) {
      return "QUADRANGLE (mfem::Geometry::SQUARE)";
    } else if (t == mfem::Geometry::TETRAHEDRON) {
      return "TETRAHEDRON";
    } else if (t == mfem::Geometry::CUBE) {
      return "HEXAHEDRON (mfem::Geometry::CUBE)";
    } else if (t == mfem::Geometry::PRISM) {
      return "PRISM";
    } else if (t == mfem::Geometry::PYRAMID) {
      return "PYRAMID";
    }
    return ctx.registerErrorMessage("unsupported geometric type");
  }  // end of to_string

  template <>
  bool getInformation<PartialQuadratureSpace>(
      Context& ctx,
      std::ostream& os,
      const PartialQuadratureSpace& s) noexcept {
    auto oinfo = getInformation(ctx, s);
    if (isInvalid(oinfo)) {
      return false;
    }
    return getInformation(ctx, os, *oinfo);
  }  // end of getInformation

  template <>
  bool getInformation<PartialQuadratureSpaceInformation>(
      Context& ctx,
      std::ostream& os,
      const PartialQuadratureSpaceInformation& info) noexcept {
    auto success = true;
    os << "- location: ";
    if (!info.name.empty()) {
      os << info.name << '\n';
    } else {
      os << info.identifier << '\n';
    }
    os << "- number of elements: " << info.number_of_cells << '\n';
    os << "- number of quadrature points: " << info.number_of_quadrature_points
       << '\n';
    if (!info.number_of_cells_by_geometric_type.empty()) {
      os << "- number of elements per geometric type:\n";
      for (const auto& [g, n] : info.number_of_cells_by_geometric_type) {
        const auto ogn = to_string(ctx, g);
        const auto ok = isValid(ogn);
        if (ok) {
          os << "  - " << *ogn << ": " << n << '\n';
        }
        success = success && ok;
      }
    }
    if (!info.number_of_quadrature_points_by_geometric_type.empty()) {
      os << "- number of quadrature points per geometric type:\n";
      for (const auto& [g, n] :
           info.number_of_quadrature_points_by_geometric_type) {
        const auto ogn = to_string(ctx, g);
        const auto ok = isValid(ogn);
        if (ok) {
          os << "  - " << *ogn << ": " << n << '\n';
        }
        success = success && ok;
      }
    }
    return success;
  }  // end of getInformation

  std::optional<PartialQuadratureSpaceInformation> synchronize(
      Context& ctx, const PartialQuadratureSpaceInformation& info) noexcept {
#ifdef MFEM_USE_MPI
    auto r = PartialQuadratureSpaceInformation{};
    // paranoïc check
    int nprocesses;
    MPI_Comm_size(info.communicator, &nprocesses);
    std::vector<size_type> ids(nprocesses);
    MPI_Allgather(&(info.identifier), 1, mpi_type<size_type>, ids.data(), 1,
                  mpi_type<size_type>, info.communicator);
    if (std::adjacent_find(ids.begin(), ids.end(), std::not_equal_to<>()) !=
        ids.end()) {
      return ctx.registerErrorMessage(
          "the given information do not refer to the same material on all "
          "processes");
    }
    r.identifier = info.identifier;
    // assuming the name is the same on all process as the identifier is
    r.name = info.name;
    //
    r.number_of_cells = info.number_of_cells;
    MPI_Allreduce(MPI_IN_PLACE, &(r.number_of_cells), 1, mpi_type<size_type>,
                  MPI_SUM, info.communicator);
    r.number_of_quadrature_points = info.number_of_quadrature_points;
    MPI_Allreduce(MPI_IN_PLACE, &(r.number_of_quadrature_points), 1,
                  mpi_type<size_type>, MPI_SUM, info.communicator);
    //
    auto nelts = std::array<size_type, mfem::Geometry::NumGeom>{};
    for (const auto [g, n] : info.number_of_cells_by_geometric_type) {
      nelts[static_cast<std::size_t>(g)] = n;
    }
    MPI_Allreduce(MPI_IN_PLACE, nelts.data(), mfem::Geometry::NumGeom,
                  mpi_type<size_type>, MPI_SUM, info.communicator);
    for (size_type i = 0; const auto& n : nelts) {
      if (n != 0) {
        r.number_of_cells_by_geometric_type.insert(
            {static_cast<mfem::Geometry::Type>(i), n});
      }
      ++i;
    }
    //
    auto nqpoints = std::array<size_type, mfem::Geometry::NumGeom>{};
    for (const auto [g, n] :
         info.number_of_quadrature_points_by_geometric_type) {
      nqpoints[static_cast<std::size_t>(g)] = n;
    }
    for (size_type g = 0; auto& n : nqpoints) {
      std::vector<size_type> all_nqpoints(nprocesses);
      MPI_Allgather(&n, 1, mpi_type<size_type>, all_nqpoints.data(), 1,
                    mpi_type<size_type>, info.communicator);
      const auto pmax =
          std::max_element(all_nqpoints.begin(), all_nqpoints.end());
      if (pmax == all_nqpoints.end()) {  // avoid warning
        abort("internal error");
      }
      // paranoïac check
      for (const auto& n2 : all_nqpoints) {
        if ((n2 != 0) && (n2 != *pmax)) {
          const auto ogn = to_string(ctx, static_cast<mfem::Geometry::Type>(g));
          if (!isValid(ogn)) {
            return {};
          }
          return ctx.registerErrorMessage(
              "the number of quadrature points for geometric type '" +
              std::string{*ogn} + "' is not the same on all processes");
        }
      }
      n = *pmax;
      ++g;
    }
    for (size_type i = 0; const auto& n : nqpoints) {
      if (n != 0) {
        r.number_of_quadrature_points_by_geometric_type.insert(
            {static_cast<mfem::Geometry::Type>(i), n});
      }
      ++i;
    }
    return r;
#else  /* MFEM_USE_MPI */
    return info;
#endif /* MFEM_USE_MPI */
  }    // end of synchronize

  bool areEquivalent(const PartialQuadratureSpace& s1,
                     const PartialQuadratureSpace& s2) noexcept {
    return s1 == s2;
  }  // end of areEquivalent

  std::optional<bool> areMappable(Context& ctx,
                                  const PartialQuadratureSpace& s1,
                                  const PartialQuadratureSpace& s2) noexcept {
    const auto& fed = s1.getFiniteElementDiscretization();
    return fed.areMappable(ctx, s1, s2);
  }  // end of areMappable

}  // end of namespace mfem_mgis
