/*!
 * \file   L2Projection.cxx
 * \brief  This file implements the functions declared in
 * `MFEMMGIS/L2Projection.hxx`
 * \author Thomas Helfer
 * \date   14/01/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/mesh/submesh/submesh.hpp"
#include "mfem/fem/linearform.hpp"
#include "mfem/fem/bilinearform.hpp"
#include "mfem/fem/bilininteg.hpp"
#include "mfem/fem/coefficient.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/pmesh.hpp"
#include "mfem/fem/pfespace.hpp"
#include "mfem/mesh/submesh/psubmesh.hpp"
#include "mfem/fem/plinearform.hpp"
#include "mfem/fem/pbilinearform.hpp"
#endif

#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"

namespace mfem_mgis {

  template <bool parallel>
  [[nodiscard]] static bool checkConsistency_impl(
      Context& ctx,
      const FiniteElementDiscretization& fed0,
      const FiniteElementDiscretization& fed1) noexcept {
    //
    const auto& mesh0 = fed0.getMesh<parallel>();
    const auto& mesh1 = fed1.getMesh<parallel>();
    if (&mesh0 != &mesh1) {
      return ctx.registerErrorMessage(
          "inconsistent finite element discretization space: "
          "underling meshes are distinct");
    }
    //
    const auto& fes0 = fed0.getFiniteElementSpace<parallel>();
    const auto& fes1 = fed1.getFiniteElementSpace<parallel>();
    if ((fes0.FEColl() != fes1.FEColl()) ||
        (fes0.GetOrdering() != fes1.GetOrdering())) {
      return ctx.registerErrorMessage(
          "inconsistent finite element discretization space: "
          "underling finite element spaces are distinct");
    }
    return true;
  }  // end of checkConsistency_impl

  [[nodiscard]] static bool checkConsistency(
      Context& ctx,
      const FiniteElementDiscretization& fed0,
      const FiniteElementDiscretization& fed1) {
    const auto parallel = fed0.describesAParallelComputation();
    if (parallel) {
      if (!fed1.describesAParallelComputation()) {
        return ctx.registerErrorMessage(
            "inconsistent finite element discretization space: one is "
            "parallel, while the other is not");
      }
#ifdef MFEM_USE_MPI
      return checkConsistency_impl<true>(ctx, fed0, fed1);
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    if (fed1.describesAParallelComputation()) {
      return ctx.registerErrorMessage(
          "inconsistent finite element discretization space: one is "
          "parallel, while the other is not");
    }
    return checkConsistency_impl<false>(ctx, fed0, fed1);
  }  // end of checkConsistency

  template <bool parallel>
  [[nodiscard]] static bool checkConsistency(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return true;
    }
    const auto& fed0 =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto& mesh = fed0.getMesh<parallel>();
    const auto& elts_attributes = mesh.attributes;
    const auto on_boundaries =
        fcts.at(0).getPartialQuadratureSpace().isDefinedOnABoundary();
    auto ids = std::vector<size_type>();
    ids.reserve(fcts.size());
    // only the measure matters: the plane hypotheses can be mixed
    const auto axisymmetrical =
        isAxisymmetrical(fcts.front().getPartialQuadratureSpace());
    for (const auto& f : fcts) {
      if (f.getNumberOfComponents() != fcts.front().getNumberOfComponents()) {
        return ctx.registerErrorMessage(
            "functions with different numbers of components given");
      }
      if (isAxisymmetrical(f.getPartialQuadratureSpace()) != axisymmetrical) {
        return ctx.registerErrorMessage(
            "quadrature functions defined with axisymmetrical modelling "
            "hypotheses cannot be projected with functions defined with other "
            "hypotheses");
      }
      const auto& qspace = f.getPartialQuadratureSpace();
      const auto& fed = qspace.getFiniteElementDiscretization();
      if (!checkConsistency(ctx, fed0, fed)) {
        return false;
      }
      if (qspace.isDefinedOnABoundary() != on_boundaries) {
        return ctx.registerErrorMessage(
            "quadrature functions defined on materials and on boundaries can "
            "not be mixed");
      }
      const auto id = [&qspace] {
        const auto l = qspace.getLocation();
        if (isValid(l.material_identifier)) {
          return l.material_identifier->id;
        }
        return l.boundary_identifier->id;
      }();
      if ((!on_boundaries) && (elts_attributes.Find(id) == -1)) {
        return ctx.registerErrorMessage("material id '" + std::to_string(id) +
                                        "' is not a element attribute");
      }
      if (std::find(ids.begin(), ids.end(), id) != ids.end()) {
        return ctx.registerErrorMessage(
            "several quadrature functions defined on " +
            qspace.getLocationName() + " given");
      }
      ids.push_back(id);
    }
    return true;
  }  // end of checkConsistency

  template <bool parallel>
  [[nodiscard]] static std::optional<bool> areDefinedOnWholeMesh_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage(
          "empty list of partial quadrature functions given");
    }
    //
    if (!checkConsistency<parallel>(ctx, fcts)) {
      return {};
    }
    // functions defined on boundaries are never defined on the whole mesh
    if (fcts.at(0).getPartialQuadratureSpace().isDefinedOnABoundary()) {
      return false;
    }
    // thanks to checkConsistency we know that the element attributes contains
    // all the material ids, so we just need to check that the number of
    // attributes equals to number of functions
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto& mesh = fed.getMesh<parallel>();
    const auto& elts_attributes = mesh.attributes;
    return elts_attributes.Size() == static_cast<size_type>(fcts.size());
  }  // end of areDefinedOnWholeMesh_impl

  [[nodiscard]] static std::optional<bool> areDefinedOnWholeMesh(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage(
          "empty list of partial quadrature functions given");
    }
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return areDefinedOnWholeMesh_impl<true>(ctx, fcts);
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return areDefinedOnWholeMesh_impl<false>(ctx, fcts);
  }

  template <bool parallel>
  [[nodiscard]] static std::optional<L2ProjectionResult<parallel>>
  createL2ProjectionResult_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage(
          "empty list of partial quadrature functions given");
    }
    if (!checkConsistency<parallel>(ctx, fcts)) {
      return {};
    }
    const auto onAll = areDefinedOnWholeMesh(ctx, fcts);
    if (isInvalid(onAll)) {
      return {};
    }
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto& mesh = fed.getMesh<parallel>();
    auto r = L2ProjectionResult<parallel>{};
    if (*onAll) {
      auto oresult = makeGridFunction<parallel>(ctx, fcts, mesh);
      if (isInvalid(oresult)) {
        return {};
      }
      r.result.swap(oresult);
      return r;
    }
    // create sub mesh
    auto ids = std::set<size_type>{};
    for (const auto& f : fcts) {
      const auto& qspace = f.getPartialQuadratureSpace();
      const auto id = [&qspace] {
        const auto l = qspace.getLocation();
        if (isValid(l.material_identifier)) {
          return l.material_identifier->id;
        }
        return l.boundary_identifier->id;
      }();
      if (!ids.insert(id).second) {
        return ctx.registerErrorMessage(
            "multiple quadrature functions defined on " +
            qspace.getLocationName());
      }
    }
    //
    const auto location =
        fcts.at(0).getPartialQuadratureSpace().isDefinedOnABoundary()
            ? MeshDiscretization::Location::ON_BOUNDARIES
            : MeshDiscretization::Location::ON_MATERIALS;
    r.submesh = fed.template getMutableSubMeshPointer<parallel>(
        ctx, Parameter::from(ids), location);
    if (isInvalid(r.submesh)) {
      return {};
    }
    //
    auto oresult = makeGridFunction<parallel>(ctx, fcts, *(r.submesh));
    if (isInvalid(oresult)) {
      return {};
    }
    r.result.swap(oresult);
    return r;
  }  // end of createL2ProjectionResult_impl

  template <>
  std::optional<L2ProjectionResult<true>> createL2ProjectionResult<true>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
#ifdef MFEM_USE_MPI
    return createL2ProjectionResult_impl<true>(ctx, fcts);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of createL2ProjectionResult

  template <>
  std::optional<L2ProjectionResult<false>> createL2ProjectionResult<false>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return createL2ProjectionResult_impl<false>(ctx, fcts);
  }  // end of createL2ProjectionResult

  template <bool parallel>
  [[nodiscard]] static std::optional<L2ProjectionResult<parallel>>
  createL2ProjectionResult_on_submesh_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::shared_ptr<SubMesh<parallel>>& submesh) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage(
          "empty list of partial quadrature functions given");
    }
    if (!checkConsistency<parallel>(ctx, fcts)) {
      return {};
    }
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    auto r = L2ProjectionResult<parallel>{};
    r.submesh = submesh;
    auto oresult = submesh
                       ? makeGridFunction<parallel>(ctx, fcts, *(r.submesh))
                       : makeGridFunction<parallel>(
                             ctx, fcts, fed.getMesh<parallel>());
    if (isInvalid(oresult)) {
      return {};
    }
    r.result.swap(oresult);
    return r;
  }  // end of createL2ProjectionResult_on_submesh_impl

  template <>
  std::optional<L2ProjectionResult<true>> createL2ProjectionResult<true>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::shared_ptr<SubMesh<true>>& submesh) noexcept {
#ifdef MFEM_USE_MPI
    return createL2ProjectionResult_on_submesh_impl<true>(ctx, fcts, submesh);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of createL2ProjectionResult

  template <>
  std::optional<L2ProjectionResult<false>> createL2ProjectionResult<false>(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::shared_ptr<SubMesh<false>>& submesh) noexcept {
    return createL2ProjectionResult_on_submesh_impl<false>(ctx, fcts, submesh);
  }  // end of createL2ProjectionResult

  struct L2ProjectionFormIntegratorBase {
    L2ProjectionFormIntegratorBase(
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts)
        : functions(makeFunctionsMapping(throwing, fcts)) {}

   private:
    [[nodiscard]] static std::
        unordered_map<size_type, ImmutablePartialQuadratureFunctionView>
        makeFunctionsMapping(
            attributes::Throwing,
            const std::vector<ImmutablePartialQuadratureFunctionView>& fcts) {
      auto functions =
          std::unordered_map<size_type,
                             ImmutablePartialQuadratureFunctionView>{};
      for (const auto& f : fcts) {
        const auto id = [&f] {
          const auto l = f.getPartialQuadratureSpace().getLocation();
          if (isValid(l.material_identifier)) {
            return l.material_identifier->id;
          }
          return l.boundary_identifier->id;
        }();
        if (!functions.insert({id, f}).second) {
          raise("multiple functions defined for material or boundary '" +
                std::to_string(id) + "'");
        }
      }
      return functions;
    }  // end of makeFunctionsMapping

   protected:
    /*!
     * \brief assemble the right hand side of the projection of a function
     * \param[out] elvect: right hand side
     * \param[in] e: finite element
     * \param[in] tr: element transformation
     * \param[in] s: partial quadrature space on which the function is defined
     * \param[in] value: function returning the value at an integration point
     */
    template <typename ValueFunction>
    void assembleRightHandSide(mfem::Vector& elvect,
                               const mfem::FiniteElement& e,
                               mfem::ElementTransformation& tr,
                               const PartialQuadratureSpace& s,
                               const ValueFunction& value) {
      this->shape.SetSize(e.GetDof());
      elvect.SetSize(e.GetDof());
      elvect = 0.0;
      // measure of the element and integral of the function
      auto measure = real{};
      auto integral = real{};
      const auto& ir = s.getIntegrationRule(e, tr);
      for (int i = 0; i != ir.GetNPoints(); ++i) {
        const auto& ip = ir.IntPoint(i);
        tr.SetIntPoint(&ip);
        const auto w = s.getIntegrationPointWeight(tr, ip);
        const auto v = w * value(i);
        measure += w;
        integral += v;
        e.CalcPhysShape(tr, this->shape);
        elvect.Add(v, this->shape);
      }
      // the measure vanishes if the element is located on the axis, and it is
      // negative in one dimension if the element is directed towards the axis
      if (computeProjectionCorrection(this->correction, this->shape, s, e,
                                      tr) &&
          (std::abs(measure) > 0)) {
        elvect.Add(integral / measure, this->correction);
      }
    }  // end of assembleRightHandSide

    // functions
    std::unordered_map<size_type, ImmutablePartialQuadratureFunctionView>
        functions;
    mfem::Vector shape;
    //! \brief see `computeProjectionCorrection`
    mfem::Vector correction;
  };

  struct ScalarL2ProjectionRHSFormIntegrator final
      : public L2ProjectionFormIntegratorBase,
        public mfem::LinearFormIntegrator {
    //
    using L2ProjectionFormIntegratorBase::L2ProjectionFormIntegratorBase;
    //
    void AssembleRHSElementVect(const mfem::FiniteElement& e,
                                mfem::ElementTransformation& tr,
                                mfem::Vector& elvect) override {
      const auto m = tr.Attribute;
      const auto& f = this->functions.at(m);
      this->assembleRightHandSide(
          elvect, e, tr, f.getPartialQuadratureSpace(), [&](const int i) {
            return f.getIntegrationPointValue(tr.ElementNo, i);
          });
    }  // end of AssembleRHSElementVect
  };

  struct ScalarL2ProjectionRHSFormIntegratorII final
      : public L2ProjectionFormIntegratorBase,
        public mfem::LinearFormIntegrator {
    //
    ScalarL2ProjectionRHSFormIntegratorII(
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const std::unordered_map<size_type, ElementsMapping>& m)
        : L2ProjectionFormIntegratorBase(fcts) {
      for (const auto& [id, mapping] : m) {
        this->inverse_mappings.insert({id, getInverseMapping(mapping)});
      }
    }

    //
    void AssembleRHSElementVect(const mfem::FiniteElement& e,
                                mfem::ElementTransformation& tr,
                                mfem::Vector& elvect) override {
      const auto m = tr.Attribute;
      const auto& f = this->functions.at(m);
      const auto& map = this->inverse_mappings.at(m);
      const auto n = tr.ElementNo < map.Size() ? map[tr.ElementNo] : -1;
#ifdef MFEM_MGIS_DEBUG
      if (n == -1) {
        mfem_mgis::abort("invalid mapping");
      }
#endif /* MFEM_MGIS_DEBUG */
      this->assembleRightHandSide(
          elvect, e, tr, f.getPartialQuadratureSpace(),
          [&](const int i) { return f.getIntegrationPointValue(n, i); });
    }  // end of AssembleRHSElementVect

   private:
    /*!
     * \brief for each location, mapping between the numbering in the targeted
     * space and the numbering of the partial quadrature space
     */
    std::unordered_map<size_type, mfem::Array<size_type>> inverse_mappings;
  };

  struct ComponentL2ProjectionRHSFormIntegrator final
      : public L2ProjectionFormIntegratorBase,
        public mfem::LinearFormIntegrator {
    //
    ComponentL2ProjectionRHSFormIntegrator(
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const size_type c)
        : L2ProjectionFormIntegratorBase(fcts), component(c) {}
    //
    void AssembleRHSElementVect(const mfem::FiniteElement& e,
                                mfem::ElementTransformation& tr,
                                mfem::Vector& elvect) override {
      const auto m = tr.Attribute;
      const auto& f = this->functions.at(m);
      this->assembleRightHandSide(elvect, e, tr, f.getPartialQuadratureSpace(),
                                  [&](const int i) {
                                    return f.getIntegrationPointValues(
                                        tr.ElementNo, i)[this->component];
                                  });
    }  // end of AssembleRHSElementVect
   private:
    const size_type component;
  };

  struct ComponentL2ProjectionRHSFormIntegratorII final
      : public L2ProjectionFormIntegratorBase,
        public mfem::LinearFormIntegrator {
    //
    ComponentL2ProjectionRHSFormIntegratorII(
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const std::unordered_map<size_type, ElementsMapping>& m,
        const size_type c)
        : L2ProjectionFormIntegratorBase(fcts), component(c) {
      for (const auto& [id, mapping] : m) {
        this->inverse_mappings.insert({id, getInverseMapping(mapping)});
      }
    }

    //
    void AssembleRHSElementVect(const mfem::FiniteElement& e,
                                mfem::ElementTransformation& tr,
                                mfem::Vector& elvect) override {
      const auto m = tr.Attribute;
      const auto& f = this->functions.at(m);
      const auto& map = this->inverse_mappings.at(m);
      const auto n = tr.ElementNo < map.Size() ? map[tr.ElementNo] : -1;
#ifdef MFEM_MGIS_DEBUG
      if (n == -1) {
        mfem_mgis::abort("invalid mapping");
      }
#endif /* MFEM_MGIS_DEBUG */
      this->assembleRightHandSide(
          elvect, e, tr, f.getPartialQuadratureSpace(), [&](const int i) {
            return f.getIntegrationPointValues(n, i)[this->component];
          });
    }  // end of AssembleRHSElementVect

   private:
    /*!
     * \brief for each location, mapping between the numbering in the targeted
     * space and the numbering of the partial quadrature space
     */
    std::unordered_map<size_type, mfem::Array<size_type>> inverse_mappings;
    //
    const size_type component;
  };

  /*!
   * \brief return true if the given partial quadrature functions are defined
   * with an axisymmetrical modelling hypothesis
   *
   * \note the hypotheses are checked for consistency by `checkConsistency`,
   * which shall be called before
   * \param[in] fcts: partial quadrature functions
   */
  [[nodiscard]] static bool areAxisymmetrical(
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return isAxisymmetrical(fcts.at(0).getPartialQuadratureSpace());
  }  // end of areAxisymmetrical

  /*!
   * \brief coefficient representing the ratio between the volume measure of a
   * solid of revolution whose axis is the z axis and the measure of its
   * meridian cross-section: \f$ 2\pi r \f$, where \f$ r \f$ is the first
   * coordinate of the physical position of the integration point
   */
  struct AxisymmetricalWeightCoefficient final : public mfem::Coefficient {
    /*!
     * \brief constructor
     * \param[in] s: scale factor
     */
    explicit AxisymmetricalWeightCoefficient(const real s = 1.0) : scale(s) {}
    mfem::real_t Eval(mfem::ElementTransformation& T,
                      const mfem::IntegrationPoint& ip) override {
      return scale * getCircumference(getRadius(T, ip));
    }
    //! \brief destructor
    ~AxisymmetricalWeightCoefficient() override = default;

   private:
    //! \brief scale factor
    real scale;
  };  // end of struct AxisymmetricalWeightCoefficient

  /*!
   * \brief mass integrator accounting for the axisymmetrical weight
   * \f$ 2\pi r \f$, where \f$ r \f$ is the first coordinate of the physical
   * position of the integration point
   *
   * The default integration rule is augmented with the polynomial degree of
   * the radius of the integration point, i.e. the one of the element
   * transformation, so that the integrand is integrated exactly.
   */
  struct AxisymmetricalMassIntegrator final : public mfem::MassIntegrator {
    /*!
     * \brief constructor
     * \param[in] q: quadrature weight coefficient
     */
    explicit AxisymmetricalMassIntegrator(mfem::Coefficient& q)
        : mfem::MassIntegrator(q) {}
    //! \brief destructor
    ~AxisymmetricalMassIntegrator() override = default;

   protected:
    const mfem::IntegrationRule* GetDefaultIntegrationRule(
        const mfem::FiniteElement& trial_fe,
        const mfem::FiniteElement& test_fe,
        const mfem::ElementTransformation& trans) const override {
      return &mfem::IntRules.Get(trial_fe.GetGeomType(),
                                 trial_fe.GetOrder() + test_fe.GetOrder() +
                                     trans.OrderW() + trans.Order());
    }
  };  // end of struct AxisymmetricalMassIntegrator

  /*!
   * \brief diffusion integrator accounting for the axisymmetrical weight
   * \f$ 2\pi r \f$, where \f$ r \f$ is the first coordinate of the physical
   * position of the integration point
   *
   * The default integration rule is augmented with the polynomial degree of
   * the radius of the integration point, i.e. the one of the element
   * transformation, so that the integrand is integrated exactly.
   */
  struct AxisymmetricalDiffusionIntegrator final
      : public mfem::DiffusionIntegrator {
    /*!
     * \brief constructor
     * \param[in] q: diffusion coefficient
     */
    explicit AxisymmetricalDiffusionIntegrator(mfem::Coefficient& q)
        : mfem::DiffusionIntegrator(q) {}
    //! \brief destructor
    ~AxisymmetricalDiffusionIntegrator() override = default;

   protected:
    const mfem::IntegrationRule* GetDefaultIntegrationRule(
        const mfem::FiniteElement& trial_fe,
        const mfem::FiniteElement& test_fe,
        const mfem::ElementTransformation& trans) const override {
      return &mfem::IntRules.Get(trial_fe.GetGeomType(),
                                 trial_fe.GetOrder() + test_fe.GetOrder() +
                                     trans.OrderW() + trans.Order());
    }
  };  // end of struct AxisymmetricalDiffusionIntegrator

  template <bool parallel>
  [[nodiscard]] static bool checkUpdateFunctionsArguments(
      Context& ctx,
      L2ProjectionResult<parallel>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    // checks
    if (l.linear_solver == nullptr) {
      return ctx.registerErrorMessage("uninitialized linear solver");
    }
    if (r.result.get() == nullptr) {
      return ctx.registerErrorMessage("uninitialized result");
    }
    // check consistency
    if (fcts.empty()) {
      return ctx.registerErrorMessage(
          "empty list of partial quadrature functions given");
    }
    if (!checkConsistency<parallel>(ctx, fcts)) {
      return {};
    }
    const auto& rfespace = getFiniteElementSpace(*(r.result));
    const auto& fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto on_boundary =
        fcts.at(0).getPartialQuadratureSpace().isDefinedOnABoundary();
    const auto fespaces_manager = fed.getFiniteElementSpacesManager();
    if (!fespaces_manager.manages(rfespace)) {
      return ctx.registerErrorMessage("inconsistent finite element spaces");
    }
    if (rfespace.GetVDim() != getNumberOfComponents(fcts.front())) {
      return ctx.registerErrorMessage("inconsistent number of components");
    }
    //
    const auto& mesh = getMesh(rfespace);
    const auto ob = fed.isDefinedOnBoundaries(ctx, mesh);
    if (isInvalid(ob)) {
      return {};
    }
    if (*ob != on_boundary) {
      return ctx.registerErrorMessage(
          "result mesh is not consistent with the partial quadrature spaces");
    }
    for (const auto& f : fcts) {
      const auto& qspace = f.getPartialQuadratureSpace();
      const auto oc = fed.contains(ctx, mesh, qspace.getLocation());
      if (isInvalid(oc)) {
        return false;
      }
      if (!(*oc)) {
        return ctx.registerErrorMessage(
            qspace.getLocationName() +
            " is not part of the mesh of the result");
      }
    }
    const auto& elts_attributes = mesh.attributes;
    for (int i = 0; i != elts_attributes.Size(); ++i) {
      const auto id = elts_attributes[i];
      const auto found = [&id, &fcts] {
        for (const auto& f : fcts) {
          const auto& qspace = f.getPartialQuadratureSpace();
          const auto fid = [&qspace] {
            const auto ql = qspace.getLocation();
            if (isValid(ql.material_identifier)) {
              return ql.material_identifier->id;
            }
            return ql.boundary_identifier->id;
          }();
          if (id == fid) {
            return true;
          }
        }
        return false;
      }();
      if (!found) {
        return ctx.registerErrorMessage(
            "no partial quadrature function defined on material or "
            "boundary '" +
            std::to_string(id) + "'");
      }
    }
    return true;
  }  // end of checkUpdateFunctionsArguments

  template <bool parallel>
  static bool updatePartialQuadratureRegularization_impl(
      Context& ctx,
      L2ProjectionResult<parallel>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      std::function<void(BilinearForm<parallel>&)>
          add_regularization_operator) {
    if (!checkUpdateFunctionsArguments(ctx, r, l, fcts)) {
      return false;
    }
    //
    *(r.result) = real{};
    //
    // Thus we introduce:
    // -  local_fespace and local_gridfunction which are only allocated
    // -  fespace and x which points with the finite element space and grid
    //    function used for the resolution
    //
    const auto fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    const auto& rfespace = getFiniteElementSpace(*(r.result));
    const auto& mesh = getMesh(rfespace);
    auto fespaces_manager = fed.getFiniteElementSpacesManager();
    auto olocal_fespace =
        fespaces_manager.template getFiniteElementSpace<parallel>(ctx, mesh, 1);
    if (isInvalid(olocal_fespace)) {
      return {};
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
      return false;
    }
    // Here begin the tricky part. In order to reduce the
    // computational cost, we will make the projection component by
    // component. But of course, if the functions are scalar, we do
    // want to avoid creating a temporary grid function and copying it
    // in *(r.result).
    //
    auto local_gridfunction = std::unique_ptr<GridFunction<parallel>>{};
    auto* const x = [&r, &rfespace, &local_gridfunction, &olocal_fespace] {
      if (rfespace.GetVDim() == 1) {
        return r.result.get();
      }
      local_gridfunction =
          std::make_unique<GridFunction<parallel>>(&(*olocal_fespace));
      return local_gridfunction.get();
    }();
    // Regularization operator
    BilinearForm<parallel> a(&(*olocal_fespace));
    add_regularization_operator(a);
    a.Assemble();
    //
    auto mappings = std::unordered_map<size_type, ElementsMapping>{};
    if (*orequiresMapping) {
      for (const auto& qf : fcts) {
        const auto& qspace = qf.getPartialQuadratureSpace();
        const auto ql = qspace.getLocation();
        const auto id = isValid(ql.material_identifier)
                            ? ql.material_identifier->id
                            : ql.boundary_identifier->id;
        const auto& os = qspace.template getFiniteElementSpace<parallel>(ctx);
        if (isInvalid(os)) {
          return false;
        }
        auto om = fed.getElementsMapping(ctx, getMesh(*os), mesh, ql);
        if (isInvalid(om)) {
          return false;
        }
        mappings.insert({id, std::move(*om)});
      }
    }
    // resolution(s)
    for (size_type c = 0; c != rfespace.GetVDim(); ++c) {
      // initialize the solution, if needed
      if (rfespace.GetVDim() != 1) {
        *x = real{};
      }
      // right-hand side
      LinearForm<parallel> b(&(*olocal_fespace));
      if (*orequiresMapping) {
        if (rfespace.GetVDim() == 1) {
          b.AddDomainIntegrator(
              new ScalarL2ProjectionRHSFormIntegratorII(fcts, mappings));
        } else {
          b.AddDomainIntegrator(
              new ComponentL2ProjectionRHSFormIntegratorII(fcts, mappings, c));
        }
      } else {
        if (rfespace.GetVDim() == 1) {
          b.AddDomainIntegrator(new ScalarL2ProjectionRHSFormIntegrator(fcts));
        } else {
          b.AddDomainIntegrator(
              new ComponentL2ProjectionRHSFormIntegrator(fcts, c));
        }
      }
      b.Assemble();
      // resolution
      mfem::Array<int> boundary_dofs;
      std::conditional_t<parallel, mfem::HypreParMatrix, mfem::SparseMatrix> A;
      mfem::Vector B, X;
      a.FormLinearSystem(boundary_dofs, *x, b, A, X, B);
      l.linear_solver->SetOperator(A);
      l.linear_solver->Mult(B, X);
      clearHypreErrors();
      if (!hasConverged(*(l.linear_solver))) {
        return ctx.registerErrorMessage("linear solver failed");
      }
      a.RecoverFEMSolution(X, b, *x);
      // copy solution to r.result, if needed
      if (rfespace.GetVDim() != 1) {
        auto& dest = *(r.result);
        const auto& src = *(x);
        const auto bynodes =
            (rfespace.GetOrdering() == mfem::Ordering::byNODES);
        if (bynodes) {
          const auto n = x->Size();
          const auto offset = x->Size() * c;
          for (size_type idx = 0; idx != n; ++idx) {
            dest[offset + idx] = src[idx];
          }
        } else {
          const auto n = rfespace.GetVDim();
          for (size_type idx = 0; idx != x->Size(); ++idx) {
            dest[idx * n + c] = src[idx];
          }
        }
      }
    }
    return true;
  }  // end of updatePartialQuadratureRegularization_impl

  template <bool parallel>
  static bool updateL2Projection_impl(
      Context& ctx,
      L2ProjectionResult<parallel>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts) {
    auto weight = AxisymmetricalWeightCoefficient{};
    return updatePartialQuadratureRegularization_impl<parallel>(
        ctx, r, l, fcts, [&weight, &fcts](BilinearForm<parallel>& a) {
          if (areAxisymmetrical(fcts)) {
            a.AddDomainIntegrator(new AxisymmetricalMassIntegrator(weight));
          } else {
            a.AddDomainIntegrator(new mfem::MassIntegrator);
          }
        });
  }  // end of updateL2Projection_impl

  template <>
  bool updateL2Projection<true>(
      Context& ctx,
      L2ProjectionResult<true>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
#ifdef MFEM_USE_MPI
    return updateL2Projection_impl<true>(ctx, r, l, fcts);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of updateL2Projection

  template <>
  bool updateL2Projection<false>(
      Context& ctx,
      L2ProjectionResult<false>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return updateL2Projection_impl<false>(ctx, r, l, fcts);
  }  // end of updateL2Projection

  template <bool parallel>
  static std::optional<L2ProjectionResult<parallel>> computeL2Projection_impl(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    auto ores = createL2ProjectionResult<parallel>(ctx, fcts);
    if (isInvalid(ores)) {
      return {};
    }
    const auto ok = updateL2Projection<parallel>(ctx, *ores, l, fcts);
    if (!ok) {
      return {};
    }
    return ores;
  }  // end of computeL2Projection_impl

  template <>
  std::optional<L2ProjectionResult<true>> computeL2Projection<true>(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
#ifdef MFEM_USE_MPI
    return computeL2Projection_impl<true>(ctx, l, fcts);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of computeL2Projection

  template <>
  std::optional<L2ProjectionResult<false>> computeL2Projection<false>(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    return computeL2Projection_impl<false>(ctx, l, fcts);
  }  // end of computeL2Projection

  template <bool parallel>
  [[nodiscard]] static bool updateImplicitGradientRegularization_impl(
      Context& ctx,
      ImplicitGradientRegularizationResult<parallel>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
    auto c = mfem::ConstantCoefficient(lc * lc);
    auto weight = AxisymmetricalWeightCoefficient{};
    auto cd = AxisymmetricalWeightCoefficient(lc * lc);
    return updatePartialQuadratureRegularization_impl<parallel>(
        ctx, r, l, fcts, [&c, &weight, &cd, &fcts](BilinearForm<parallel>& a) {
          if (areAxisymmetrical(fcts)) {
            a.AddDomainIntegrator(new AxisymmetricalMassIntegrator(weight));
            a.AddDomainIntegrator(new AxisymmetricalDiffusionIntegrator(cd));
          } else {
            a.AddDomainIntegrator(new mfem::MassIntegrator);
            a.AddDomainIntegrator(new mfem::DiffusionIntegrator(c));
          }
        });
  }  // end of updateImplicitGradientRegularization_impl

  template <>
  bool updateImplicitGradientRegularization<true>(
      Context& ctx,
      ImplicitGradientRegularizationResult<true>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
#ifdef MFEM_USE_MPI
    return updateImplicitGradientRegularization_impl<true>(ctx, r, l, fcts, lc);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of updateImplicitGradientRegularization

  template <>
  bool updateImplicitGradientRegularization<false>(
      Context& ctx,
      ImplicitGradientRegularizationResult<false>& r,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
    return updateImplicitGradientRegularization_impl<false>(ctx, r, l, fcts,
                                                            lc);
  }  // end of updateImplicitGradientRegularization

  template <bool parallel>
  static std::optional<ImplicitGradientRegularizationResult<parallel>>
  computeImplicitGradientRegularization_impl(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
    auto ores = createL2ProjectionResult<parallel>(ctx, fcts);
    if (isInvalid(ores)) {
      return {};
    }
    const auto ok =
        updateImplicitGradientRegularization<parallel>(ctx, *ores, l, fcts, lc);
    if (!ok) {
      return {};
    }
    return ores;
  }  // end of computeImplicitGradientRegularization_impl

  template <>
  std::optional<ImplicitGradientRegularizationResult<true>>
  computeImplicitGradientRegularization<true>(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
#ifdef MFEM_USE_MPI
    return computeImplicitGradientRegularization_impl<true>(ctx, l, fcts, lc);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of computeImplicitGradientRegularization

  template <>
  std::optional<ImplicitGradientRegularizationResult<false>>
  computeImplicitGradientRegularization<false>(
      Context& ctx,
      LinearSolverHandler& l,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const real lc) noexcept {
    return computeImplicitGradientRegularization_impl<false>(ctx, l, fcts, lc);
  }  // end of computeImplicitGradientRegularization

}  // end of namespace mfem_mgis
