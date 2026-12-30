/*!
 * \file   src/PartialQuadratureFunction.cxx
 * \brief  This file implements the `PartialQuadratureFunction` class
 * \author Thomas Helfer
 * \date   8/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <set>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include "mfem/mesh/submesh/submesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/gridfunc.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/submesh/psubmesh.hpp"
#include "mfem/fem/pfespace.hpp"
#include "mfem/fem/pgridfunc.hpp"
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"

#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"

namespace mfem_mgis {

  template <bool parallel>
  static std::shared_ptr<PartialQuadratureFunction>
  PartialQuadratureFunction_evaluate(
      const PartialQuadratureSpace& s,
      std::function<real(const mfem::FiniteElement&,
                         mfem::ElementTransformation&)> f) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto& fespace = s.getFiniteElementSpace<parallel>(ctx) | or_raise;
    const auto id = [&s] {
      const auto l = s.getLocation();
      if (isValid(l.boundary_identifier)) {
        return l.boundary_identifier->id;
      }
      return l.material_identifier->id;
    }();
    auto values = std::make_shared<PartialQuadratureFunction>(s, 1);
    for (size_type i = 0; i != fespace.GetNE(); ++i) {
      if (fespace.GetAttribute(i) != id) {
        continue;
      }
      const auto& fe = *(fespace.GetFE(i));
      auto& tr = *(fespace.GetElementTransformation(i));
      const auto& ir = s.getIntegrationRule(fe, tr);
      for (size_type g = 0; g != ir.GetNPoints(); ++g) {
        // get the gradients of the shape functions
        const auto& ip = ir.IntPoint(g);
        tr.SetIntPoint(&ip);
        values->getIntegrationPointValue(i, g) = f(fe, tr);
      }
    }
    return values;
  }  // end of PartialQuadratureFunction_evaluate

  template <bool parallel>
  static std::shared_ptr<PartialQuadratureFunction>
  PartialQuadratureFunction_evaluateOnBoundary(
      const PartialQuadratureSpace& s,
      std::function<real(const mfem::FiniteElement&,
                         mfem::ElementTransformation&)> f) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto& fespace = s.getFiniteElementSpace<parallel>(ctx) | or_raise;
    const auto l = s.getLocation();
    const auto id = l.boundary_identifier->id;
    auto values = std::make_shared<PartialQuadratureFunction>(s, 1);
    for (size_type i = 0; i != fespace.GetNBE(); ++i) {
      if (fespace.GetBdrAttribute(i) != id) {
        continue;
      }
      const auto& fe = *(fespace.GetBE(i));
      auto& tr = *(fespace.GetBdrElementTransformation(i));
      const auto& ir = s.getIntegrationRule(fe, tr);
      for (size_type g = 0; g != ir.GetNPoints(); ++g) {
        // get the gradients of the shape functions
        const auto& ip = ir.IntPoint(g);
        tr.SetIntPoint(&ip);
        values->getIntegrationPointValue(i, g) = f(fe, tr);
      }
    }
    return values;
  }  // end of PartialQuadratureFunction_evaluateOnBoundary

  std::shared_ptr<PartialQuadratureFunction>
  PartialQuadratureFunction::evaluate(
      const PartialQuadratureSpace& s,
      std::function<real(const mfem::FiniteElement&,
                         mfem::ElementTransformation&)> f) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto& fed = s.getFiniteElementDiscretization();
    const auto l = s.getLocation();
    if (isValid(l.material_identifier)) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return PartialQuadratureFunction_evaluate<true>(s, f);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return PartialQuadratureFunction_evaluate<false>(s, f);
    }
    const auto is_mesh_defined_on_boundary = [&fed, &s, &ctx, &or_raise] {
#ifdef MFEM_USE_MPI
      if (fed.describesAParallelComputation()) {
        const auto& mesh =
            *((s.getFiniteElementSpace<true>(ctx) | or_raise).GetParMesh());
        return fed.isDefinedOnBoundaries(ctx, mesh) | or_raise;
      }
      const auto& mesh =
          *((s.getFiniteElementSpace<false>(ctx) | or_raise).GetMesh());
      return fed.isDefinedOnBoundaries(ctx, mesh) | or_raise;
#else  /* MFEM_USE_MPI */
      const auto& mesh =
          *((s.getFiniteElementSpace<false>(ctx) | or_raise).GetMesh());
      return fed.isDefinedOnBoundaries(ctx, mesh) | or_raise;
#endif /* MFEM_USE_MPI */
    }();
    if (is_mesh_defined_on_boundary) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return PartialQuadratureFunction_evaluate<true>(s, f);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return PartialQuadratureFunction_evaluate<false>(s, f);
    }
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return PartialQuadratureFunction_evaluateOnBoundary<true>(s, f);
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return PartialQuadratureFunction_evaluateOnBoundary<false>(s, f);
  }  // end of evaluate

  std::shared_ptr<PartialQuadratureFunction>
  PartialQuadratureFunction::evaluate(const PartialQuadratureSpace& s,
                                      std::function<real(real, real)> f) {
    const auto n = getSpaceDimension(s.getFiniteElementDiscretization());
    if (n != 2) {
      raise("PartialQuadratureFunction::evaluate: invalid space dimension");
    }
    return PartialQuadratureFunction::evaluate(
        s, [&f](const mfem::FiniteElement&, mfem::ElementTransformation& tr) {
          mfem::Vector p;
          tr.Transform(tr.GetIntPoint(), p);
          return f(p[0], p[1]);
        });
  }  // end of evaluate

  std::shared_ptr<PartialQuadratureFunction>
  PartialQuadratureFunction::evaluate(const PartialQuadratureSpace& s,
                                      std::function<real(real, real, real)> f) {
    const auto n = getSpaceDimension(s.getFiniteElementDiscretization());
    if (n != 3) {
      raise("PartialQuadratureFunction::evaluate: invalid space dimension");
    }
    return PartialQuadratureFunction::evaluate(
        s, [&f](const mfem::FiniteElement&, mfem::ElementTransformation& tr) {
          mfem::Vector p;
          tr.Transform(tr.GetIntPoint(), p);
          return f(p[0], p[1], p[2]);
        });
  }  // end of evaluate

  static void checkViewSpecifications(attributes::Throwing,
                                      const ViewSpecifications& specs) {
    if (specs.data_begin < 0) {
      raise("invalid start of the data");
    }
    if (specs.data_size <= 0) {
      raise("invalid data size");
    }
    if (specs.data_begin + specs.data_size > specs.data_stride) {
      raise("data range is outside the stride: data offset is (" +
            std::to_string(specs.data_begin) + "), data size is (" +
            std::to_string(specs.data_size) + "), and data stride is (" +
            std::to_string(specs.data_stride) + ")");
    }
  }  // end of checkViewSpecifications

  ImmutablePartialQuadratureFunctionView::
      ImmutablePartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                             const ViewSpecifications& specs)
      : qspace(s) {
    checkViewSpecifications(throwing, specs);
    //
    this->data_begin = specs.data_begin;
    this->data_size = specs.data_size;
    this->data_stride = specs.data_stride;
  }  // end of ImmutablePartialQuadratureFunctionView

  ImmutablePartialQuadratureFunctionView::
      ImmutablePartialQuadratureFunctionView(const PartialQuadratureSpace& s,
                                             std::span<const real> v,
                                             const ViewSpecifications& specs)
      : ImmutablePartialQuadratureFunctionView(s, specs) {
    if (v.size() !=
        this->qspace.getNumberOfIntegrationPoints() * specs.data_stride) {
      raise("invalid value size");
    }
    this->immutable_values = v;
  }  // end of ImmutablePartialQuadratureFunctionView

  ImmutablePartialQuadratureFunctionView::
      ImmutablePartialQuadratureFunctionView(
          ImmutablePartialQuadratureFunctionView&&) noexcept = default;

  ImmutablePartialQuadratureFunctionView::
      ImmutablePartialQuadratureFunctionView(
          const ImmutablePartialQuadratureFunctionView&) noexcept = default;

  const real* ImmutablePartialQuadratureFunctionView::data(
      const size_type e, const size_type i) const {
    return this->data(this->qspace.getOffset(e) + i);
  }  // end of data

  const real& ImmutablePartialQuadratureFunctionView::getIntegrationPointValue(
      const size_type e, const size_type i) const {
    return this->getIntegrationPointValue(this->qspace.getOffset(e) + i);
  }  // end of getIntegrationPointValue

  std::span<const real>
  ImmutablePartialQuadratureFunctionView::getIntegrationPointValues(
      const size_type e, const size_type i) const {
    return this->getIntegrationPointValues(this->qspace.getOffset(e) + i);
  }  // end of getIntegrationPointValues

  bool ImmutablePartialQuadratureFunctionView::checkCompatibility(
      const ImmutablePartialQuadratureFunctionView& v) const {
    if (this->getPartialQuadratureSpace() != v.getPartialQuadratureSpace()) {
      return false;
    }
    return this->data_size == v.getNumberOfComponents();
  }  // end of checkCompatibility

  bool ImmutablePartialQuadratureFunctionView::setName(
      Context& ctx, std::string_view n) noexcept {
    if (!isValidPartialQuadratureFunctionName(n)) {
      return ctx.registerErrorMessage("'" + std::string{n} +
                                      "' is not a valid name for a partial "
                                      "quadrature function");
    }
    this->name = std::string{n};
    return true;
  }  // end of setName

  OptionalReference<const std::string>
  ImmutablePartialQuadratureFunctionView::getName(Context& ctx) const noexcept {
    if (mgis::isInvalid(this->name)) {
      return ctx.registerErrorMessage(
          "the partial quadrature function has no name");
    }
    return OptionalReference<const std::string>{&(*this->name)};
  }  // end of getName

  ImmutablePartialQuadratureFunctionView::
      ~ImmutablePartialQuadratureFunctionView() = default;

  PartialQuadratureFunctionStorage::
      PartialQuadratureFunctionStorage() noexcept = default;

  PartialQuadratureFunctionStorage::PartialQuadratureFunctionStorage(
      PartialQuadratureFunctionStorage&&) noexcept = default;

  PartialQuadratureFunctionStorage::PartialQuadratureFunctionStorage(
      const size_type s)
      : local_values_storage(s) {}  // end of PartialQuadratureFunctionStorage

  PartialQuadratureFunctionStorage::PartialQuadratureFunctionStorage(
      std::span<const real> v)
      : local_values_storage(v.begin(), v.end()) {
  }  // end of PartialQuadratureFunctionStorage

  PartialQuadratureFunctionStorage::~PartialQuadratureFunctionStorage() =
      default;

  PartialQuadratureFunction::PartialQuadratureFunction(
      PartialQuadratureFunction&& f)
      : PartialQuadratureFunctionStorage(std::move(f)),
        PartialQuadratureFunctionView(
            f.qspace,
            this->local_values_storage.empty()
                ? f.mutable_values
                : std::span<real>{this->local_values_storage},
            {.data_begin = f.getDataOffset(),
             .data_size = f.getNumberOfComponents(),
             .data_stride = f.getDataStride()}) {
    this->name = std::move(f.name);
  }  // end of PartialQuadratureFunction

  [[nodiscard]] std::optional<PartialQuadratureFunction>
  PartialQuadratureFunction::copy(
      Context& ctx, const ImmutablePartialQuadratureFunctionView& v) noexcept {
    try {
      return {PartialQuadratureFunction(v)};
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of ImmutablePartialQuadratureFunctionView

  PartialQuadratureFunction::PartialQuadratureFunction(
      const PartialQuadratureSpace& s, const size_type nv)
      : PartialQuadratureFunctionStorage(nv * s.getNumberOfIntegrationPoints()),
        PartialQuadratureFunctionView(
            s,
            std::span<real>{this->local_values_storage},
            {.data_begin = 0, .data_size = nv, .data_stride = nv}) {
  }  // end of PartialQuadratureFunction::PartialQuadratureFunction

  std::optional<PartialQuadratureFunction> PartialQuadratureFunction::borrow(
      Context& ctx,
      const PartialQuadratureSpace& s,
      std::span<real> v,
      const ViewSpecifications& specs) noexcept {
    try {
      return {PartialQuadratureFunction(s, StorageMode::EXTERNAL_STORAGE, v,
                                        specs)};
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of borrow

  PartialQuadratureFunction::PartialQuadratureFunction(
      const PartialQuadratureSpace& s,
      const StorageMode sm,
      std::span<real> v,
      const ViewSpecifications& specs)
      : PartialQuadratureFunctionStorage(
            (sm == StorageMode::EXTERNAL_STORAGE) ? std::span<real>{} : v),
        PartialQuadratureFunctionView(
            s,
            (sm == StorageMode::EXTERNAL_STORAGE)
                ? v
                : std::span<real>{this->local_values_storage},
            specs) {
    if (v.size() != specs.data_stride * getSpaceSize(s)) {
      raise("invalid values size");
    }
    checkViewSpecifications(throwing, specs);
  }  // end of PartialQuadratureFunction

  PartialQuadratureFunction::PartialQuadratureFunction(
      const ImmutablePartialQuadratureFunctionView& v)
      : PartialQuadratureFunction(v.getPartialQuadratureSpace(),
                                  v.getNumberOfComponents()) {
    this->name = v.name;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    assign_values(ctx, *this, v) | or_raise;
  }  // end of PartialQuadratureFunction

  [[nodiscard]] static bool assign_values_impl(
      Context& ctx,
      PartialQuadratureFunctionView f,
      const ImmutablePartialQuadratureFunctionView& v) noexcept {
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto n = getSpaceSize(qspace);
    const auto nc = f.getNumberOfComponents();
    auto* f_values = f.getValues().data() + f.getDataOffset();
    const auto* const v_values = v.getValues().data() + v.getDataOffset();
    const auto fs = f.getDataStride();
    const auto vs = v.getDataStride();
    const auto f_data_continuous = fs == nc;
    if (f_data_continuous) {
      ctx.assertOrTerminate(f.getDataOffset() == 0,
                            "inconsistent function view, offset shall be null");
      if (vs == v.getNumberOfComponents()) {
        // data are also continous in v
        std::copy(v_values, v_values + n * nc, f_values);
      } else {
        if (nc == 1) {
          // special case for scalars
          for (size_type i = 0; i != n; ++i) {
            f_values[i] = v_values[i * vs];
          }
        } else {
          auto pvalues = f_values;
          for (size_type i = 0; i != n; ++i) {
            const auto b = v_values + i * vs;
            const auto e = b + nc;
            std::copy(b, e, pvalues);
            pvalues += nc;
          }
        }
      }
    } else {
      if (nc == 1) {
        for (size_type i = 0; i != n; ++i) {
          f_values[i * fs] = v_values[i * vs];
        }
      } else {
        for (size_type i = 0; i != n; ++i) {
          const auto b = v_values + i * vs;
          const auto e = b + nc;
          std::copy(b, e, f_values + i * fs);
        }
      }
    }
    return true;
  }  // end of assign_values_impl

  template <bool parallel>
  [[nodiscard]] static bool assign_values_impl_with_elts_mapping(
      Context& ctx,
      PartialQuadratureFunctionView f,
      const ImmutablePartialQuadratureFunctionView& v) noexcept {
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto& vqspace = v.getPartialQuadratureSpace();
    const auto& fed = qspace.getFiniteElementDiscretization();
    const auto nc = f.getNumberOfComponents();
    const auto& os = qspace.template getFiniteElementSpace<parallel>(ctx);
    const auto& ovs = vqspace.template getFiniteElementSpace<parallel>(ctx);
    if (!areValid(os, ovs)) {
      return false;
    }
    // collective call
    const auto omapping = fed.getElementsMapping(
        ctx, getMesh(*os), getMesh(*ovs), qspace.getLocation());
    if (isInvalid(omapping)) {
      return false;
    }
    const auto& mapping = *omapping;
    if ((nc == f.getDataStride()) && (nc == v.getDataStride())) {
      // data for one element are continuous, no loops over integration points
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto e = mapping.from_indexes[k];
        const auto ve = mapping.to_indexes[k];
        const auto ng = qspace.getNumberOfQuadraturePoints(e);
        if (ng != vqspace.getNumberOfQuadraturePoints(ve)) {
          return ctx.registerErrorMessage(
              "unmatched number of integration points");
        }
        const auto* const src = v.data(ve, 0);
        std::copy(src, src + nc * ng, f.data(e, 0));
      }
    } else {
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto e = mapping.from_indexes[k];
        const auto ve = mapping.to_indexes[k];
        const auto ng = qspace.getNumberOfQuadraturePoints(e);
        if (ng != vqspace.getNumberOfQuadraturePoints(ve)) {
          return ctx.registerErrorMessage(
              "unmatched number of integration points");
        }
        for (size_type g = 0; g != ng; ++g) {
          const auto* const src = v.data(ve, g);
          std::copy(src, src + nc, f.data(e, g));
        }
      }
    }
    return true;
  }  // end of assign_values_impl_with_elts_mapping

  bool assign_values_on_current_process(
      Context& ctx,
      PartialQuadratureFunctionView f,
      const ImmutablePartialQuadratureFunctionView& v) noexcept {
    //
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto& mesh = qspace.getMeshDiscretization();
    //
    if (mesh != v.getPartialQuadratureSpace().getMeshDiscretization()) {
      return ctx.registerErrorMessage("unmatched mesh discretization");
    }
    //
    if (qspace.getLocation() != v.getPartialQuadratureSpace().getLocation()) {
      return ctx.registerErrorMessage("unmatched location");
    }
    if (f.getNumberOfComponents() != v.getNumberOfComponents()) {
      return ctx.registerErrorMessage("unmatched number of components");
    }
    //
    const auto orequiresMapping = [&ctx, &mesh, &qspace,
                                   &v]() -> std::optional<bool> {
      if (mesh.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        const auto& os = qspace.template getFiniteElementSpace<true>(ctx);
        const auto& ovs =
            v.getPartialQuadratureSpace().template getFiniteElementSpace<true>(
                ctx);
        if (!areValid(os, ovs)) {
          return {};
        }
        return &getMesh(*os) != &getMesh(*ovs);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      const auto& os = qspace.template getFiniteElementSpace<false>(ctx);
      const auto& ovs =
          v.getPartialQuadratureSpace().template getFiniteElementSpace<false>(
              ctx);
      if (!areValid(os, ovs)) {
        return {};
      }
      return &getMesh(*os) != &getMesh(*ovs);
    }();
    if (isInvalid(orequiresMapping)) {
      return false;
    }
    if (!*orequiresMapping) {
      // local checks: no collective call is made in this case
      const auto n = getSpaceSize(qspace);
      if (n != getSpaceSize(v.getPartialQuadratureSpace())) {
        return ctx.registerErrorMessage("unmatched space size");
      }
      if (n == 0) {
        return true;
      }
      return assign_values_impl(ctx, f, v);
    }
    if (mesh.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return assign_values_impl_with_elts_mapping<true>(ctx, f, v);
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return assign_values_impl_with_elts_mapping<false>(ctx, f, v);
  }  // end of assign_values_on_current_process

  bool assign_values(Context& ctx,
                     PartialQuadratureFunctionView f,
                     const ImmutablePartialQuadratureFunctionView& v) noexcept {
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto& mesh = qspace.getMeshDiscretization();
    const auto success = assign_values_on_current_process(ctx, f, v);
    return isTrueOnAllProcesses(mesh, success);
  }  // end of assign_values

  real* PartialQuadratureFunctionView::data(const size_type e,
                                            const size_type i) {
    return this->data(this->qspace.getOffset(e) + i);
  }  // end of getIntegrationPointValues

  real& PartialQuadratureFunctionView::getIntegrationPointValue(
      const size_type e, const size_type i) {
    return this->getIntegrationPointValue(this->qspace.getOffset(e) + i);
  }  // end of getIntegrationPointValues

  std::span<real> PartialQuadratureFunctionView::getIntegrationPointValues(
      const size_type e, const size_type i) {
    return this->getIntegrationPointValues(this->qspace.getOffset(e) + i);
  }  // end of getIntegrationPointValues

  PartialQuadratureFunction::~PartialQuadratureFunction() = default;

  /*!
   * \brief base class of the coefficients used to build a grid function from
   * partial quadrature functions.
   *
   * The values of a partial quadrature function are only known at the
   * integration points of its quadrature space. In each element, those values
   * are projected (in the L2 sense) on the shape functions of the element. The
   * coefficients return the value of this local projection, which can be
   * evaluated anywhere in the element and in particular at its nodes.
   *
   * \note The `index` member of the integration point passed to `Eval` is
   * deliberately not used. Its meaning depends on the caller: it is the index
   * of a node when a grid function is projected, the index of a quadrature
   * point in an integrator.
   */
  struct PartialQuadratureFunctionsCoefficientBase {
    /*!
     * \brief constructor
     * \param[in] s: finite element space of the grid function
     * \param[in] fcts: functions
     */
    PartialQuadratureFunctionsCoefficientBase(
        const mfem::FiniteElementSpace& s,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts)
        : fespace(&s) {
      if (fcts.empty()) {
        raise("no functions defined");
      }
      const auto n = fcts.at(0).getNumberOfComponents();
      const auto on_boundary =
          fcts.at(0).getPartialQuadratureSpace().isDefinedOnABoundary();
      for (const auto& f : fcts) {
        const auto& qspace = f.getPartialQuadratureSpace();
        const auto l = qspace.getLocation();
        if (on_boundary != qspace.isDefinedOnABoundary()) {
          raise(
              "mixing quadrature functions on material and on boundary is not "
              "allowed");
        }
        const auto id = [l] {
          if (isValid(l.boundary_identifier)) {
            return l.boundary_identifier->id;
          }
          return l.material_identifier->id;
        }();
        if (!this->functions.insert({id, f}).second) {
          raise("multiple functions defined for " + qspace.getLocationName());
        }
        if (n != f.getNumberOfComponents()) {
          raise("inconsistent number of components");
        }
      }
    }
    //
    PartialQuadratureFunctionsCoefficientBase(
        PartialQuadratureFunctionsCoefficientBase&&) = default;
    PartialQuadratureFunctionsCoefficientBase(
        const PartialQuadratureFunctionsCoefficientBase&) = default;
    PartialQuadratureFunctionsCoefficientBase& operator=(
        PartialQuadratureFunctionsCoefficientBase&&) = default;
    PartialQuadratureFunctionsCoefficientBase& operator=(
        const PartialQuadratureFunctionsCoefficientBase&) = default;
    ~PartialQuadratureFunctionsCoefficientBase() = default;

   protected:
    //
    static void doScalarFunctionsChecks(
        attributes::Throwing,
        const std::unordered_map<size_type,
                                 ImmutablePartialQuadratureFunctionView>&
            fcts) {
      for (const auto& [mid, f] : fcts) {
        static_cast<void>(mid);
        if (f.getNumberOfComponents() != 1) {
          raise("non scalar function given");
        }
      }
    }  // end of checkScalarFunction

    /*!
     * \brief evaluate the local projection of a function
     * \param[out] values: values of the projection at the given point
     * \param[in] f: function
     * \param[in, out] tr: transformation of the element of the grid function
     * \param[in] ip: point at which the projection is evaluated
     * \param[in] n: number of the element in the mesh of the quadrature space
     */
    void evaluate(mfem::Vector& values,
                  const ImmutablePartialQuadratureFunctionView& f,
                  mfem::ElementTransformation& tr,
                  const mfem::IntegrationPoint& ip,
                  const size_type n) {
      const auto& fe = *(this->fespace->GetFE(tr.ElementNo));
      if (this->element != tr.ElementNo) {
        this->computeNodalValues(f, fe, tr, n);
        this->element = tr.ElementNo;
        tr.SetIntPoint(&ip);
      }
      fe.CalcShape(ip, this->shape);
      this->nodal_values.MultTranspose(this->shape, values);
    }  // end of evaluate

    std::unordered_map<size_type, ImmutablePartialQuadratureFunctionView>
        functions;

   private:
    /*!
     * \brief compute the values at the nodes of an element of the local
     * projection of a function
     * \param[in] f: function
     * \param[in] fe: finite element of the grid function
     * \param[in, out] tr: transformation of the element of the grid function
     * \param[in] n: number of the element in the mesh of the quadrature space
     */
    void computeNodalValues(const ImmutablePartialQuadratureFunctionView& f,
                            const mfem::FiniteElement& fe,
                            mfem::ElementTransformation& tr,
                            const size_type n) {
      const auto nnodes = fe.GetDof();
      const auto nc = f.getNumberOfComponents();
      this->shape.SetSize(nnodes);
      const auto& qspace = f.getPartialQuadratureSpace();
      // mass matrix, integrated exactly: under the axisymmetrical
      // hypotheses, the integrand involves the radius of the integration
      // point, whose polynomial degree is the one of the transformation
      const auto mass_order = 2 * fe.GetOrder() + tr.OrderW() +
                              (isAxisymmetrical(qspace) ? tr.Order() : 0);
      this->mass_matrix.SetSize(nnodes, nnodes);
      this->mass_matrix = 0.;
      const auto& mir = mfem::IntRules.Get(fe.GetGeomType(), mass_order);
      for (int i = 0; i != mir.GetNPoints(); ++i) {
        const auto& ip = mir.IntPoint(i);
        tr.SetIntPoint(&ip);
        fe.CalcShape(ip, this->shape);
        mfem::AddMult_a_VVt(qspace.getIntegrationPointWeight(tr, ip),
                            this->shape, this->mass_matrix);
      }
      // right hand side, integrated with the rule of the quadrature space
      this->rhs.SetSize(nnodes, nc);
      this->rhs = 0.;
      auto measure = real{};
      this->integral.SetSize(nc);
      this->integral = 0.;
      const auto& ir = qspace.getIntegrationRule(fe, tr);
      for (int i = 0; i != ir.GetNPoints(); ++i) {
        const auto& ip = ir.IntPoint(i);
        tr.SetIntPoint(&ip);
        fe.CalcShape(ip, this->shape);
        const auto w = qspace.getIntegrationPointWeight(tr, ip);
        const auto fvalues = f.getIntegrationPointValues(n, i);
        measure += w;
        for (size_type c = 0; c != nc; ++c) {
          this->integral[c] += w * fvalues[c];
        }
        for (int k = 0; k != nnodes; ++k) {
          for (size_type c = 0; c != nc; ++c) {
            this->rhs(k, c) += w * this->shape[k] * fvalues[c];
          }
        }
      }
      if (computeProjectionCorrection(this->correction, this->shape, qspace, fe,
                                      tr) &&
          (std::abs(measure) > 0)) {
        this->integral /= measure;
        mfem::AddMultVWt(this->correction, this->integral, this->rhs);
      }
      //
      this->mass_matrix.Invert();
      this->nodal_values.SetSize(nnodes, nc);
      mfem::Mult(this->mass_matrix, this->rhs, this->nodal_values);
    }  // end of computeNodalValues

    //! \brief finite element space of the grid function
    const mfem::FiniteElementSpace* fespace;
    //! \brief element for which the nodal values have been computed
    int element = -1;
    //! \brief values of the local projection at the nodes of the element
    mfem::DenseMatrix nodal_values;
    //! \brief mass matrix of the element
    mfem::DenseMatrix mass_matrix;
    //! \brief integral of the function over the element
    mfem::Vector integral;
    //! \brief see `computeProjectionCorrection`
    mfem::Vector correction;
    //! \brief right hand side of the local projection
    mfem::DenseMatrix rhs;
    //! \brief values of the shape functions
    mfem::Vector shape;
  };  // end of PartialQuadratureFunctionsCoefficientBase

  struct PartialQuadratureFunctionsScalarCoefficient final
      : public PartialQuadratureFunctionsCoefficientBase,
        public mfem::Coefficient {
    //
    PartialQuadratureFunctionsScalarCoefficient(
        const mfem::FiniteElementSpace& s,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts)
        : PartialQuadratureFunctionsCoefficientBase(s, fcts), value(1) {
      doScalarFunctionsChecks(throwing, this->functions);
    }
    //
    PartialQuadratureFunctionsScalarCoefficient(
        PartialQuadratureFunctionsScalarCoefficient&&) = delete;
    PartialQuadratureFunctionsScalarCoefficient(
        const PartialQuadratureFunctionsScalarCoefficient&) = default;
    PartialQuadratureFunctionsScalarCoefficient& operator=(
        PartialQuadratureFunctionsScalarCoefficient&&) = delete;
    PartialQuadratureFunctionsScalarCoefficient& operator=(
        const PartialQuadratureFunctionsScalarCoefficient&) = default;
    //
    double Eval(mfem::ElementTransformation& tr,
                const mfem::IntegrationPoint& i) override {
      const auto mid = tr.Attribute;
      const auto p = this->functions.find(mid);
      if (p == this->functions.end()) {
        return 0.;
      }
      this->evaluate(this->value, p->second, tr, i, tr.ElementNo);
      return this->value[0];
    }  // end of Eval

   private:
    //! \brief value of the local projection
    mfem::Vector value;
  };

  struct PartialQuadratureFunctionsScalarCoefficientII final
      : public PartialQuadratureFunctionsCoefficientBase,
        public mfem::Coefficient {
    //
    PartialQuadratureFunctionsScalarCoefficientII(
        const mfem::FiniteElementSpace& s,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const std::unordered_map<size_type, ElementsMapping>& m)
        : PartialQuadratureFunctionsCoefficientBase(s, fcts), value(1) {
      doScalarFunctionsChecks(throwing, this->functions);
      for (const auto& [id, mapping] : m) {
        this->inverse_mappings.insert({id, getInverseMapping(mapping)});
      }
    }
    //
    PartialQuadratureFunctionsScalarCoefficientII(
        PartialQuadratureFunctionsScalarCoefficientII&&) = delete;
    PartialQuadratureFunctionsScalarCoefficientII(
        const PartialQuadratureFunctionsScalarCoefficientII&) = default;
    PartialQuadratureFunctionsScalarCoefficientII& operator=(
        PartialQuadratureFunctionsScalarCoefficientII&&) = delete;
    PartialQuadratureFunctionsScalarCoefficientII& operator=(
        const PartialQuadratureFunctionsScalarCoefficientII&) = delete;
    //
    double Eval(mfem::ElementTransformation& tr,
                const mfem::IntegrationPoint& i) override {
      const auto mid = tr.Attribute;
      const auto p = this->functions.find(mid);
      if (p == this->functions.end()) {
        return 0.;
      }
      const auto& map = this->inverse_mappings.at(mid);
      const auto n = tr.ElementNo < map.Size() ? map[tr.ElementNo] : -1;
#ifdef MFEM_MGIS_DEBUG
      if (n == -1) {
        mfem_mgis::abort("invalid mapping");
      }
#endif /* MFEM_MGIS_DEBUG */
      this->evaluate(this->value, p->second, tr, i, n);
      return this->value[0];
    }  // end of Eval
   private:
    /*!
     * \brief for each location, mapping between the numbering in the targeted
     * space and the numbering of the partial quadrature space
     */
    std::unordered_map<size_type, mfem::Array<size_type>> inverse_mappings;
    //! \brief value of the local projection
    mfem::Vector value;
  };

  struct PartialQuadratureFunctionsVectorCoefficient final
      : public PartialQuadratureFunctionsCoefficientBase,
        public mfem::VectorCoefficient {
    //
    PartialQuadratureFunctionsVectorCoefficient(
        const mfem::FiniteElementSpace& s,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts)
        : PartialQuadratureFunctionsCoefficientBase(s, fcts),
          mfem::VectorCoefficient(fcts.at(0).getNumberOfComponents()) {}
    //
    PartialQuadratureFunctionsVectorCoefficient(
        PartialQuadratureFunctionsVectorCoefficient&&) = default;
    PartialQuadratureFunctionsVectorCoefficient(
        const PartialQuadratureFunctionsVectorCoefficient&) = default;
    PartialQuadratureFunctionsVectorCoefficient& operator=(
        PartialQuadratureFunctionsVectorCoefficient&&) = default;
    PartialQuadratureFunctionsVectorCoefficient& operator=(
        const PartialQuadratureFunctionsVectorCoefficient&) = default;
    //
    void Eval(mfem::Vector& values,
              mfem::ElementTransformation& tr,
              const mfem::IntegrationPoint& ip) override {
      const auto mid = tr.Attribute;
      const auto p = this->functions.find(mid);
      if (p == this->functions.end()) {
        values = 0.;
        return;
      }
      values.SetSize(this->GetVDim());
      this->evaluate(values, p->second, tr, ip, tr.ElementNo);
    }  // end of Eval
  };

  struct PartialQuadratureFunctionsVectorCoefficientII final
      : public PartialQuadratureFunctionsCoefficientBase,
        public mfem::VectorCoefficient {
    //
    PartialQuadratureFunctionsVectorCoefficientII(
        const mfem::FiniteElementSpace& s,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const std::unordered_map<size_type, ElementsMapping>& m)
        : PartialQuadratureFunctionsCoefficientBase(s, fcts),
          mfem::VectorCoefficient(fcts.at(0).getNumberOfComponents()) {
      for (const auto& [id, mapping] : m) {
        this->inverse_mappings.insert({id, getInverseMapping(mapping)});
      }
    }
    //
    PartialQuadratureFunctionsVectorCoefficientII(
        PartialQuadratureFunctionsVectorCoefficientII&&) = delete;
    PartialQuadratureFunctionsVectorCoefficientII(
        const PartialQuadratureFunctionsVectorCoefficientII&) = default;
    PartialQuadratureFunctionsVectorCoefficientII& operator=(
        PartialQuadratureFunctionsVectorCoefficientII&&) = delete;
    PartialQuadratureFunctionsVectorCoefficientII& operator=(
        const PartialQuadratureFunctionsVectorCoefficientII&) = delete;
    //
    void Eval(mfem::Vector& values,
              mfem::ElementTransformation& tr,
              const mfem::IntegrationPoint& ip) override {
      const auto mid = tr.Attribute;
      const auto p = this->functions.find(mid);
      if (p == this->functions.end()) {
        values = 0.;
        return;
      }
      const auto& map = this->inverse_mappings.at(mid);
      const auto n = tr.ElementNo < map.Size() ? map[tr.ElementNo] : -1;
#ifdef MFEM_MGIS_DEBUG
      if (n == -1) {
        mfem_mgis::abort("invalid mapping");
      }
#endif /* MFEM_MGIS_DEBUG */
      values.SetSize(this->GetVDim());
      this->evaluate(values, p->second, tr, ip, n);
    }  // end of Eval

   private:
    /*!
     * \brief for each location, mapping between the numbering in the targeted
     * space and the numbering of the partial quadrature space
     */
    std::unordered_map<size_type, mfem::Array<size_type>> inverse_mappings;
  };

  template <bool parallel>
  static void update_impl_with_boundary_api(
      PartialQuadratureFunctionView& dest,
      const FiniteElementSpace<parallel>& grid_fespace,
      const GridFunction<parallel>& src,
      const ElementsMapping& mapping) noexcept {
    const auto& qspace = dest.getPartialQuadratureSpace();
    if (dest.getNumberOfComponents() == 1) {
      // scalar case
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto i = mapping.from_indexes[k];
        const auto idx = mapping.to_indexes[k];
        const auto& fe = *(grid_fespace.GetBE(idx));
        auto& tr = *(grid_fespace.GetBdrElementTransformation(idx));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          dest.getIntegrationPointValue(i, g) = src.GetValue(tr, ip);
        }
      }
    } else {
      // vectorial case
      const auto nc = dest.getNumberOfComponents();
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto i = mapping.from_indexes[k];
        const auto idx = mapping.to_indexes[k];
        const auto& fe = *(grid_fespace.GetBE(idx));
        auto& tr = *(grid_fespace.GetBdrElementTransformation(idx));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          auto v = dest.getIntegrationPointValues(i, g);
          auto tmp = mfem::Vector(v.data(), nc);
          src.GetVectorValue(tr, ip, tmp);
        }
      }
    }
  }  // end of update_impl_with_boundary_api

  template <bool parallel>
  static void update_impl_with_element_api(
      PartialQuadratureFunctionView& dest,
      const FiniteElementSpace<parallel>& grid_fespace,
      const GridFunction<parallel>& src,
      const ElementsMapping& mapping) noexcept {
    const auto& qspace = dest.getPartialQuadratureSpace();
    if (dest.getNumberOfComponents() == 1) {
      // scalar case
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto i = mapping.from_indexes[k];
        const auto idx = mapping.to_indexes[k];
        const auto& fe = *(grid_fespace.GetFE(idx));
        auto& tr = *(grid_fespace.GetElementTransformation(idx));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          dest.getIntegrationPointValue(i, g) = src.GetValue(tr, ip);
        }
      }
    } else {
      // vectorial case
      const auto nc = dest.getNumberOfComponents();
      for (size_type k = 0; k != mapping.from_indexes.Size(); ++k) {
        const auto i = mapping.from_indexes[k];
        const auto idx = mapping.to_indexes[k];
        const auto& fe = *(grid_fespace.GetFE(idx));
        auto& tr = *(grid_fespace.GetElementTransformation(idx));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          auto v = dest.getIntegrationPointValues(i, g);
          auto tmp = mfem::Vector(v.data(), nc);
          src.GetVectorValue(tr, ip, tmp);
        }
      }
    }
  }  // end of update_impl_with_element_api

  template <bool parallel>
  static void update_impl_with_boundary_api(
      PartialQuadratureFunctionView& dest,
      const FiniteElementSpace<parallel>& grid_fespace,
      const GridFunction<parallel>& src) noexcept {
    const auto& qspace = dest.getPartialQuadratureSpace();
    if (dest.getNumberOfComponents() == 1) {
      // scalar case
      for (const auto& [i, offset] : qspace.getOffsets()) {
        static_cast<void>(offset);
        const auto& fe = *(grid_fespace.GetBE(i));
        auto& tr = *(grid_fespace.GetBdrElementTransformation(i));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          dest.getIntegrationPointValue(i, g) = src.GetValue(tr, ip);
        }
      }
    } else {
      // vectorial case
      const auto nc = dest.getNumberOfComponents();
      for (const auto& [i, offset] : qspace.getOffsets()) {
        static_cast<void>(offset);
        const auto& fe = *(grid_fespace.GetBE(i));
        auto& tr = *(grid_fespace.GetBdrElementTransformation(i));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          auto v = dest.getIntegrationPointValues(i, g);
          auto tmp = mfem::Vector(v.data(), nc);
          src.GetVectorValue(tr, ip, tmp);
        }
      }
    }
  }  // end of update_impl_with_boundary_api

  template <bool parallel>
  static void update_impl_with_element_api(
      PartialQuadratureFunctionView& dest,
      const FiniteElementSpace<parallel>& grid_fespace,
      const GridFunction<parallel>& src) noexcept {
    const auto& qspace = dest.getPartialQuadratureSpace();
    if (dest.getNumberOfComponents() == 1) {
      // scalar case
      for (const auto& [i, offset] : qspace.getOffsets()) {
        static_cast<void>(offset);
        const auto& fe = *(grid_fespace.GetFE(i));
        auto& tr = *(grid_fespace.GetElementTransformation(i));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          dest.getIntegrationPointValue(i, g) = src.GetValue(tr, ip);
        }
      }
    } else {
      // vectorial case
      const auto nc = dest.getNumberOfComponents();
      for (const auto& [i, offset] : qspace.getOffsets()) {
        static_cast<void>(offset);
        const auto& fe = *(grid_fespace.GetFE(i));
        auto& tr = *(grid_fespace.GetElementTransformation(i));
        const auto& ir = qspace.getIntegrationRule(fe, tr);
        for (size_type g = 0; g != ir.GetNPoints(); ++g) {
          // get the gradients of the shape functions
          const auto& ip = ir.IntPoint(g);
          tr.SetIntPoint(&ip);
          auto v = dest.getIntegrationPointValues(i, g);
          auto tmp = mfem::Vector(v.data(), nc);
          src.GetVectorValue(tr, ip, tmp);
        }
      }
    }
  }  // end of update_impl_with_element_api

  template <bool parallel>
  [[nodiscard]] static bool update_impl(
      Context& ctx,
      PartialQuadratureFunctionView& dest,
      const GridFunction<parallel>& src) noexcept {
    const auto& qspace = dest.getPartialQuadratureSpace();
    const auto& fed = qspace.getFiniteElementDiscretization();
    if constexpr (parallel) {
      if (!fed.describesAParallelComputation()) {
        return ctx.registerErrorMessage(
            "partial quadrature function is not built on a parallel finite "
            "element space");
      }
    } else {
      if (fed.describesAParallelComputation()) {
        return ctx.registerErrorMessage(
            "partial quadrature function is built on a parallel finite "
            "element space");
      }
    }
    const auto ofespace = qspace.template getFiniteElementSpace<parallel>(ctx);
    if (isInvalid(ofespace)) {
      return false;
    }
    const auto& fespace = *ofespace;
    const auto& grid_fespace = getFiniteElementSpace(src);
    if (!fed.template isSibling<parallel>(grid_fespace)) {
      return ctx.registerErrorMessage("unmatched finite element space");
    }
    if (dest.getNumberOfComponents() != src.VectorDim()) {
      return ctx.registerErrorMessage(
          "unmatched number of components (" +
          std::to_string(dest.getNumberOfComponents()) +
          " for the quadrature function and " +
          std::to_string(src.VectorDim()) + " for the grid function)");
    }
    const auto oboundary_api = fed.shallUseBoundaryElementsAPI(
        ctx, getMesh(grid_fespace), qspace.getLocation());
    if (isInvalid(oboundary_api)) {
      return {};
    }
    if (&(getMesh(fespace)) != &(getMesh(grid_fespace))) {
      const auto omapping = fed.getElementsMapping(
          ctx, getMesh(fespace), getMesh(grid_fespace), qspace.getLocation());
      if (isInvalid(omapping)) {
        return {};
      }
      if (*oboundary_api) {
        update_impl_with_boundary_api<parallel>(dest, grid_fespace, src,
                                                *omapping);
      } else {
        update_impl_with_element_api<parallel>(dest, grid_fespace, src,
                                               *omapping);
      }
    } else {
      if (*oboundary_api) {
        update_impl_with_boundary_api<parallel>(dest, grid_fespace, src);
      } else {
        update_impl_with_element_api<parallel>(dest, grid_fespace, src);
      }
    }
    return true;
  }  // end of update_impl

#ifdef MFEM_USE_MPI
  bool update(Context& ctx,
              PartialQuadratureFunctionView& dest,
              const GridFunction<true>& src) noexcept {
    return update_impl<true>(ctx, dest, src);
  }    // end of update
#endif /* MFEM_USE_MPI */

  bool update(Context& ctx,
              PartialQuadratureFunctionView& dest,
              const GridFunction<false>& src) noexcept {
    return update_impl<false>(ctx, dest, src);
  }  // end of update

  /*!
   * \brief check that the given functions are defined on all the materials or
   * on all the boundaries of the mesh of a grid function, and on those only
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions
   * \param[in] mesh: mesh of the grid function
   * \return true on success
   *
   * \note the elements on which no function is defined would contribute to
   * the nodal averages with null values.
   * \note location identifiers are compared, rather than attributes, as the
   * attributes of a submesh defined on boundaries are boundary identifiers.
   */
  template <bool parallel>
  [[nodiscard]] static bool checkGridFunctionMesh(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Mesh<parallel>& mesh) noexcept {
    // locations on which the functions are defined
    auto locations = std::set<LocationIdentifier>{};
    for (const auto& f : fcts) {
      if (f.getNumberOfComponents() != fcts.front().getNumberOfComponents()) {
        return ctx.registerErrorMessage(
            "functions with different numbers of components given");
      }
      const auto& qspace = f.getPartialQuadratureSpace();
      const auto& fed = qspace.getFiniteElementDiscretization();
      const auto omesh = qspace.template getMesh<parallel>(ctx);
      if (isInvalid(omesh)) {
        return false;
      }
      const auto ql = qspace.getLocation();
      const auto oc = fed.contains(ctx, mesh, ql);
      if (isInvalid(oc)) {
        return false;
      }
      if (!*(oc)) {
        return ctx.registerErrorMessage(
            qspace.getLocationName() +
            " is not part of the mesh of the grid function");
      }
      if (!locations.empty()) {
        const auto& l = *(locations.begin());
        if (isValid(l.material_identifier) != isValid(ql.material_identifier)) {
          return ctx.registerErrorMessage(
              "functions defined on materials and on boundaries can not be "
              "mixed");
        }
      }
      if (!locations.insert(ql).second) {
        return ctx.registerErrorMessage("multiple functions defined on " +
                                        qspace.getLocationName());
      }
    }
    const auto functions_on_boundaries = [&locations] {
      const auto& l = *(locations.begin());
      return isValid(l.boundary_identifier);
    }();
    // locations associated with the mesh of the grid function
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto omesh_on_boundaries = fed.isDefinedOnBoundaries(ctx, mesh);
    if (isInvalid(omesh_on_boundaries)) {
      return false;
    }
    if (*omesh_on_boundaries != functions_on_boundaries) {
      return ctx.registerErrorMessage(
          "can't update a grid function on materials with quadrature functions "
          "on boundaries");
    }
    auto mesh_locations = std::set<LocationIdentifier>{};
    if (*omesh_on_boundaries) {
      for (const auto a : mesh.attributes) {
        mesh_locations.insert(BoundaryIdentifier{.id = a});
      }
    } else {
      for (const auto a : mesh.attributes) {
        mesh_locations.insert(MaterialIdentifier{.id = a});
      }
    }
    if (locations != mesh_locations) {
      return ctx.registerErrorMessage(
          "the materials or boundaries on which the functions are defined do "
          "not match those of the mesh of the grid function");
    }
    return true;
  }  // end of checkGridFunctionMesh

  template <bool parallel>
  static std::unique_ptr<GridFunction<parallel>> makeGridFunction_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("no functions defined");
    }
    const auto n = fcts.at(0).getNumberOfComponents();
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (!checkGridFunctionMesh<parallel>(ctx, fcts, fed.getMesh<parallel>())) {
      return {};
    }
    auto m = fed.getFiniteElementSpacesManager();
    auto fespace = m.getFiniteElementSpace<parallel>(ctx, n);
    if (isInvalid(fespace)) {
      return {};
    }
    return std::make_unique<GridFunction<parallel>>(fespace.get());
  }

  template <>
  std::unique_ptr<GridFunction<true>> makeGridFunction<true>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
#ifdef MFEM_USE_MPI
    return makeGridFunction_impl<true>(ctx, fcts);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }

  template <>
  std::unique_ptr<GridFunction<false>> makeGridFunction<false>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return makeGridFunction_impl<false>(ctx, fcts);
  }

  template <bool parallel>
  static std::unique_ptr<GridFunction<parallel>> makeGridFunction_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Mesh<parallel>& mesh) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("no functions defined");
    }
    const auto n = fcts.at(0).getNumberOfComponents();
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (!checkGridFunctionMesh<parallel>(ctx, fcts, mesh)) {
      return {};
    }
    auto fespace = fed.getFiniteElementSpacesManager()
                       .template getFiniteElementSpace<parallel>(ctx, mesh, n);
    if (isInvalid(fespace)) {
      return {};
    }
    return std::make_unique<GridFunction<parallel>>(fespace.get());
  }

  template <>
  std::unique_ptr<GridFunction<true>> makeGridFunction<true>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Mesh<true>& mesh) noexcept {
#ifdef MFEM_USE_MPI
    return makeGridFunction_impl<true>(ctx, fcts, mesh);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }

  template <>
  std::unique_ptr<GridFunction<false>> makeGridFunction<false>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Mesh<false>& mesh) noexcept {
    return makeGridFunction_impl<false>(ctx, fcts, mesh);
  }

  template <bool parallel>
  static std::unique_ptr<GridFunction<parallel>> makeGridFunction_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const SubMesh<parallel>& mesh) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("no functions defined");
    }
    const auto n = fcts.at(0).getNumberOfComponents();
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (!checkGridFunctionMesh<parallel>(ctx, fcts, mesh)) {
      return {};
    }
    auto fespace = fed.getFiniteElementSpacesManager()
                       .template getFiniteElementSpace<parallel>(ctx, mesh, n);
    if (isInvalid(fespace)) {
      return {};
    }
    return std::make_unique<GridFunction<parallel>>(fespace.get());
  }

  template <>
  std::unique_ptr<GridFunction<true>> makeGridFunction<true>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const SubMesh<true>& mesh) noexcept {
#ifdef MFEM_USE_MPI
    return makeGridFunction_impl<true>(ctx, fcts, mesh);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }

  template <>
  std::unique_ptr<GridFunction<false>> makeGridFunction<false>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const SubMesh<false>& mesh) noexcept {
    return makeGridFunction_impl<false>(ctx, fcts, mesh);
  }

  template <bool parallel>
  [[nodiscard]] static bool updateGridFunction_impl(
      Context& ctx,
      GridFunction<parallel>& f,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("no functions defined");
    }
    const auto n = fcts.at(0).getNumberOfComponents();
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto& ofes =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementSpace<parallel>(
            ctx);
    if (isInvalid(ofes)) {
      return {};
    }
    const auto& fespace = getFiniteElementSpace(f);
    if (!fed.template isSibling<parallel>(fespace)) {
      return ctx.registerErrorMessage("inconsistent finite element space");
    }
    const auto& mesh = getMesh(fespace);
    if ((fespace.GetVDim() != n) ||  //
        (ofes->FEColl() != fespace.FEColl()) ||
        (ofes->GetOrdering() != fespace.GetOrdering())) {
      return ctx.registerErrorMessage("inconsistent grid function");
    }
    if (!checkGridFunctionMesh<parallel>(ctx, fcts, mesh)) {
      return false;
    }
    const auto orequiresMapping = [&mesh, &fcts,
                                   &ctx]() -> std::optional<bool> {
      for (const auto& qf : fcts) {
        const auto& os = qf.getPartialQuadratureSpace()
                             .template getFiniteElementSpace<parallel>(ctx);
        if (isInvalid(os)) {
          return {};
        }
        if (&mesh != &getMesh(*os)) {
          return true;
        }
      }
      return false;
    }();
    if (isInvalid(orequiresMapping)) {
      return {};
    }
    if (*orequiresMapping) {
      auto mappings = std::unordered_map<size_type, ElementsMapping>{};
      for (const auto& qf : fcts) {
        const auto& qspace = qf.getPartialQuadratureSpace();
        const auto l = qspace.getLocation();
        const auto id = isValid(l.material_identifier)
                            ? l.material_identifier->id
                            : l.boundary_identifier->id;
        const auto& os = qspace.template getFiniteElementSpace<parallel>(ctx);
        if (isInvalid(os)) {
          return false;
        }
        auto om =
            fed.getElementsMapping(ctx, getMesh(*os), getMesh(fespace), l);
        if (isInvalid(om)) {
          return false;
        }
        mappings.insert({id, std::move(*om)});
      }
      if (n == 1u) {
        auto c = PartialQuadratureFunctionsScalarCoefficientII(fespace, fcts,
                                                               mappings);
        f.ProjectDiscCoefficient(c, mfem::GridFunction::ARITHMETIC);
      } else {
        auto c = PartialQuadratureFunctionsVectorCoefficientII(fespace, fcts,
                                                               mappings);
        f.ProjectDiscCoefficient(c, mfem::GridFunction::ARITHMETIC);
      }
    } else {
      if (n == 1u) {
        auto c = PartialQuadratureFunctionsScalarCoefficient(fespace, fcts);
        f.ProjectDiscCoefficient(c, mfem::GridFunction::ARITHMETIC);
      } else {
        auto c = PartialQuadratureFunctionsVectorCoefficient(fespace, fcts);
        f.ProjectDiscCoefficient(c, mfem::GridFunction::ARITHMETIC);
      }
    }
    return true;
  }

  template <>
  bool updateGridFunction<true>(
      Context& ctx,
      GridFunction<true>& f,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
#ifdef MFEM_USE_MPI
    return updateGridFunction_impl<true>(ctx, f, fcts);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }

  template <>
  bool updateGridFunction<false>(
      Context& ctx,
      GridFunction<false>& f,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return updateGridFunction_impl<false>(ctx, f, fcts);
  }


  [[nodiscard]] static PartialQuadratureFunction getCoordinates_impl(
      Context& ctx, const PartialQuadratureSpace& s) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto& fespace = s.getFiniteElementSpace<false>(ctx) | or_raise;
    const auto dim = static_cast<size_type>(
        getSpaceDimension(s.getFiniteElementDiscretization()));
    PartialQuadratureFunction f(s, dim);
    const auto use_bdr_api = s.shallUseBoundaryElementsAPI();
    /* iterate over the elements of the space: the keys of the offsets map
     * are the element numbers of the space. They are boundary element
     * numbers if the space is built on the boundary elements of the mesh */
    for (const auto& [e, o] : s.getOffsets()) {
      static_cast<void>(o);
      const auto& fe =
          use_bdr_api ? *(fespace.GetBE(e)) : *(fespace.GetFE(e));
      auto& tr = use_bdr_api ? *(fespace.GetBdrElementTransformation(e))
                             : *(fespace.GetElementTransformation(e));
      const auto& ir = s.getIntegrationRule(fe, tr);
      for (size_type g = 0; g != ir.GetNPoints(); ++g) {
        const auto& ip = ir.IntPoint(g);
        tr.SetIntPoint(&ip);
        mfem::Vector p;
        tr.Transform(ip, p);
        auto values = f.getIntegrationPointValues(e, g);
        for (size_type k = 0; k != dim; ++k) {
          values[k] = p[k];
        }
      }
    }
    return f;
  }  // end of getCoordinates_impl


  PartialQuadratureFunction getCoordinates(Context& ctx,
                                           const PartialQuadratureSpace& s) {
    const auto& fed = s.getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      reportUnsupportedParallelComputations();
    }
    return getCoordinates_impl(ctx, s);
  }  // end of getCoordinates

}  // end of namespace mfem_mgis

#ifdef MGIS_FUNCTION_SUPPORT

namespace mfem_mgis {

  const PartialQuadratureSpace& getSpace(
      const ImmutablePartialQuadratureFunctionView& f) {
    return f.getPartialQuadratureSpace();
  }

  const PartialQuadratureSpace& getSpace(const PartialQuadratureFunction& f) {
    return f.getPartialQuadratureSpace();
  }

}  // end of namespace mfem_mgis

#endif /* MGIS_FUNCTION_SUPPORT */
