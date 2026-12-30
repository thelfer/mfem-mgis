/*!
 * \file   src/DOFFunction.cxx
 * \brief  This file implements the `DOFFunction` class
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <vector>
#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/DofCoordinates.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"

namespace mfem_mgis {

  const char* const DOFFunction::MaterialParameter = "Material";
  const char* const DOFFunction::BoundaryParameter = "Boundary";
  const char* const DOFFunction::NumberOfComponentsParameter =
      "NumberOfComponents";
  const char* const DOFFunction::NameParameter = "Name";


  [[nodiscard]] static const Parameter& extractParameter(const Parameters& params,
                                                  std::string_view name) {
    // `Parameters` hides its map base: the values are retrieved by
    // iterating over the dictionary
    for (const auto& [k, v] : params) {
      if (k == name) {
        return v;
      }
    }
    raise("DOFFunction: missing parameter '" + std::string{name} + "'");
  }  // end of extractParameter

  [[nodiscard]] static LocationIdentifier extractLocationIdentifier(
      Context& ctx, const MeshDiscretization& md,
      const Parameters& params) {
    const auto has_material =
        params.contains(DOFFunction::MaterialParameter);
    const auto has_boundary =
        params.contains(DOFFunction::BoundaryParameter);
    if (has_material == has_boundary) {
      raise("DOFFunction: exactly one of the '" +
            std::string{DOFFunction::MaterialParameter} + "' and '" +
            std::string{DOFFunction::BoundaryParameter} +
            "' parameters is required");
    }
    if (has_material) {
      const auto& p =
          extractParameter(params, DOFFunction::MaterialParameter);
      const auto id = md.getMaterialIdentifier(ctx, p);
      if (!id) {
        raise("DOFFunction: the material described by the '" +
              std::string{DOFFunction::MaterialParameter} +
              "' parameter does not exist");
      }
      return LocationIdentifier{
          MeshDiscretization::MaterialIdentifier{.id = *id}};
    }
    const auto& p =
        extractParameter(params, DOFFunction::BoundaryParameter);
    const auto id = md.getBoundaryIdentifier(ctx, p);
    if (!id) {
      raise("DOFFunction: the boundary described by the '" +
            std::string{DOFFunction::BoundaryParameter} +
            "' parameter does not exist");
    }
    return LocationIdentifier{
        MeshDiscretization::BoundaryIdentifier{.id = *id}};
  }  // end of extractLocationIdentifier

  [[nodiscard]] static DOFSpace buildSpaceFromManager(
      Context& ctx, const FiniteElementSpacesManager& manager,
      const Parameters& params) {
    const auto nc = get_if<int>(throwing, params,
                                DOFFunction::NumberOfComponentsParameter, 1);
    if (nc < 1) {
      raise("DOFFunction: invalid number of components (" +
            std::to_string(nc) + ")");
    }
    const auto fed = FiniteElementDiscretization(
        ctx, manager,
        Parameters{{FiniteElementDiscretization::UnknownsSize, nc}});
    return DOFSpace(fed, extractLocationIdentifier(ctx, fed, params));
  }  // end of buildSpaceFromManager

  [[nodiscard]] static DOFSpace buildSpaceFromDiscretization(
      Context& ctx, const FiniteElementDiscretization& fed,
      const Parameters& params) {
    return DOFSpace(fed, extractLocationIdentifier(ctx, fed, params));
  }  // end of buildSpaceFromDiscretization


  DOFFunction::DOFFunction(Context& ctx,
                           const FiniteElementSpacesManager& manager,
                           const Parameters& params)
      : space(buildSpaceFromManager(ctx, manager, params)) {
    this->n_components =
        get_if<int>(throwing, params,
                    DOFFunction::NumberOfComponentsParameter, 1);
    this->applyName(params);
    this->finalize();
  }  // end of DOFFunction

  DOFFunction::DOFFunction(Context& ctx,
                           const FiniteElementDiscretization& fed,
                           const Parameters& params)
      : space(buildSpaceFromDiscretization(ctx, fed, params)) {
    this->n_components = mfem_mgis::getNumberOfComponents(fed);
    this->applyName(params);
    this->finalize();
  }  // end of DOFFunction

  DOFFunction::DOFFunction(Context& ctx, const DOFSpace& s,
                           const size_type nc)
      : space(s) {
    if (nc < 1) {
      auto or_raise = ctx.getThrowingFailureHandler();
      ctx.registerErrorMessage(
          "DOFFunction: invalid number of components (" +
          std::to_string(nc) + ")") | or_raise;
    }
    this->n_components = nc;
    this->finalize();
  }  // end of DOFFunction

  void DOFFunction::applyName(const Parameters& params) {
    if (!params.contains(DOFFunction::NameParameter)) {
      return;
    }
    const auto oname = get_if<std::string>(
        throwing, params, DOFFunction::NameParameter, std::string{});
    if (!isValidPartialQuadratureFunctionName(oname)) {
      raise("DOFFunction: '" + oname +
            "' is not a valid name for a dof function");
    }
    this->name = oname;
  }  // end of applyName

  bool DOFFunction::setName(Context& ctx, std::string_view n) noexcept {
    if (!isValidPartialQuadratureFunctionName(n)) {
      return ctx.registerErrorMessage("'" + std::string{n} +
                                      "' is not a valid name for a dof "
                                      "function");
    }
    this->name = std::string{n};
    return true;
  }  // end of setName

  OptionalReference<const std::string> DOFFunction::getName(
      Context& ctx) const noexcept {
    if (mgis::isInvalid(this->name)) {
      return ctx.registerErrorMessage("the dof function has no name");
    }
    return OptionalReference<const std::string>{&(*this->name)};
  }  // end of getName

  void DOFFunction::finalize() {
    const auto ncells = this->space.getNumberOfCells();
    this->cell_offsets.resize(ncells + 1);
    this->cell_offsets[0] = 0;
    for (size_type c = 0; c != ncells; ++c) {
      this->cell_offsets[c + 1] =
          this->cell_offsets[c] + this->space.getNumberOfPoints(c);
    }
    this->values.assign(
        static_cast<size_type>(this->space.getSpaceSize()) *
            this->n_components,
        real{0});
  }  // end of finalize

  const DOFSpace& DOFFunction::getSpace() const noexcept {
    return this->space;
  }  // end of getSpace

  size_type DOFFunction::getNumberOfComponents() const noexcept {
    return this->n_components;
  }  // end of getNumberOfComponents

  size_type DOFFunction::getSpaceSize() const noexcept {
    return this->space.getSpaceSize();
  }  // end of getSpaceSize

  std::span<real> DOFFunction::operator()(const size_type c,
                                          const size_type p) {
    if (c < 0 || c >= this->space.getNumberOfCells()) {
      raise("DOFFunction::operator(): invalid cell index (" +
            std::to_string(c) + ")");
    }
    if (p < 0 || p >= this->space.getNumberOfPoints(c)) {
      raise("DOFFunction::operator(): invalid point index (" +
            std::to_string(p) + ")");
    }
    const auto offset = (this->cell_offsets[c] + p) *
                        static_cast<size_type>(this->n_components);
    return std::span<real>(this->values.data() + offset, this->n_components);
  }  // end of operator()

  std::span<const real> DOFFunction::operator()(const size_type c,
                                                const size_type p) const {
    if (c < 0 || c >= this->space.getNumberOfCells()) {
      raise("DOFFunction::operator(): invalid cell index (" +
            std::to_string(c) + ")");
    }
    if (p < 0 || p >= this->space.getNumberOfPoints(c)) {
      raise("DOFFunction::operator(): invalid point index (" +
            std::to_string(p) + ")");
    }
    const auto offset = (this->cell_offsets[c] + p) *
                        static_cast<size_type>(this->n_components);
    return std::span<const real>(this->values.data() + offset,
                                 this->n_components);
  }  // end of operator()

  std::span<real> DOFFunction::getValues() noexcept {
    return std::span<real>(this->values);
  }  // end of getValues

  DOFFunction::~DOFFunction() = default;

  const DOFSpace& getSpace(const DOFFunction& f) {
    return f.getSpace();
  }  // end of getSpace

  mgis::size_type getNumberOfComponents(const DOFFunction& f) {
    return static_cast<mgis::size_type>(f.getNumberOfComponents());
  }  // end of getNumberOfComponents

  DOFFunction getCoordinates(Context& ctx, const DOFSpace& s) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto& fed = s.getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      reportUnsupportedParallelComputations();
    }
    const auto& md = static_cast<const MeshDiscretization&>(fed);
    const auto dim = static_cast<size_type>(getSpaceDimension(md));
    DOFFunction f(ctx, s, dim);
    // gather the coordinates of the degrees of freedom
    const auto coordinates =
        makeDofCoordinates(md, fed.getFiniteElementCollection());
    const auto* const data = coordinates.coordinates.GetData();
    const auto ndofs =
        static_cast<size_type>(coordinates.coordinates.Size()) / dim;
    for (size_type c = 0; c != s.getNumberOfCells(); ++c) {
      const auto points = s.getCellPoints(c);
      for (size_type p = 0; p != points.size(); ++p) {
        const auto d = points[p];
        if (d >= ndofs) {
          ctx.registerErrorMessage(
              "getCoordinates: the degree of freedom (" +
              std::to_string(d) +
              ") is out of the range of the coordinates") | or_raise;
        }
        auto values = f(c, p);
        for (size_type k = 0; k != dim; ++k) {
          // the coordinates are stored component-major: the k-th coordinate
          // of the d-th degree of freedom is stored at k * ndofs + d
          values[k] = data[k * ndofs + d];
        }
      }
    }
    return f;
  }  // end of getCoordinates

}  // namespace mfem_mgis