/*!
 * \file   tests/unit_tests/BehaviourIntegratorCRTPBaseTest.cxx
 * \brief  This test checks that the CRTP bases of the behaviour integrators
 * give the radius of the integration points and the shape functions to the
 * methods of the integrators
 * \date   30/12/2026
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/fem/fe.hpp"
#include "mfem/fem/eltrans.hpp"
#include "mfem/fem/intrules.hpp"
#include "mfem/general/optparser.hpp"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/FiniteStrainBehaviourOptions.hxx"
#include "MGIS/Behaviour/MaterialStateManager.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/StandardBehaviourIntegratorCRTPBase.hxx"
#include "MFEMMGIS/FBarBehaviourIntegratorCRTPBase.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

struct {
  const char* library = nullptr;
} parameters;

namespace mfem_mgis {

  // forward declarations
  struct RadiusTestStandardBehaviourIntegrator;
  struct RadiusTestFBarBehaviourIntegrator;

  /*!
   * \brief specialisation of the `BehaviourIntegratorTraits` class for
   * `RadiusTestStandardBehaviourIntegrator`
   */
  template <>
  struct BehaviourIntegratorTraits<RadiusTestStandardBehaviourIntegrator> {
    //! \brief number of components of the unknowns
    static constexpr size_type unknownsSize = 2;
    //! \brief if the computation of the gradients requires the shape functions
    static constexpr bool gradientsComputationRequiresShapeFunctions = true;
    /*!
     * \brief if the computation of the gradients requires the derivatives of
     * the shape functions
     */
    static constexpr bool
        gradientsComputationRequiresShapeFunctionsDerivatives = true;
    //! \brief if the external state variables are updated from the unknowns
    static constexpr bool updateExternalStateVariablesFromUnknownsValues =
        false;
    //! \brief if the radius of the integration points is required
    static constexpr bool requiresRadius = true;
    /*!
     * \brief if the computation of the inner forces requires the shape
     * functions
     */
    static constexpr bool innerForcesComputationRequiresShapeFunctions = true;
  };

  /*!
   * \brief specialisation of the `BehaviourIntegratorTraits` class for
   * `RadiusTestFBarBehaviourIntegrator`
   */
  template <>
  struct BehaviourIntegratorTraits<RadiusTestFBarBehaviourIntegrator> {
    //! \brief number of components of the unknowns
    static constexpr size_type unknownsSize = 2;
    //! \brief if the computation of the gradients requires the shape functions
    static constexpr bool gradientsComputationRequiresShapeFunctions = true;
    /*!
     * \brief if the computation of the gradients requires the derivatives of
     * the shape functions
     */
    static constexpr bool
        gradientsComputationRequiresShapeFunctionsDerivatives = true;
    //! \brief if the external state variables are updated from the unknowns
    static constexpr bool updateExternalStateVariablesFromUnknownsValues =
        false;
    //! \brief if the radius of the integration points is required
    static constexpr bool requiresRadius = true;
    /*!
     * \brief if the computation of the inner forces requires the shape
     * functions
     */
    static constexpr bool innerForcesComputationRequiresShapeFunctions = true;
  };

  /*!
   * \brief a behaviour integrator deriving from
   * `StandardBehaviourIntegratorCRTPBase` used to check that the radius of the
   * integration points and the shape functions are given to the methods of the
   * integrator
   */
  struct RadiusTestStandardBehaviourIntegrator final
      : StandardBehaviourIntegratorCRTPBase<
            RadiusTestStandardBehaviourIntegrator> {
    //! \brief a dummy structure
    struct RotationMatrix {};
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] m: material attribute
     * \param[in] b_ptr: behaviour
     */
    RadiusTestStandardBehaviourIntegrator(
        const FiniteElementDiscretization& fed,
        const size_type m,
        std::unique_ptr<const Behaviour> b_ptr)
        : StandardBehaviourIntegratorCRTPBase<
              RadiusTestStandardBehaviourIntegrator>(
              buildQuadratureSpace(fed, m), std::move(b_ptr)) {}
    const mfem::IntegrationRule& getIntegrationRule(
        const mfem::FiniteElement& e,
        const mfem::ElementTransformation& tr) const override {
      return mfem::IntRules.Get(e.GetGeomType(), 2 * tr.OrderGrad(&e));
    }
    bool integrate(const mfem::FiniteElement& e,
                   mfem::ElementTransformation& tr,
                   const mfem::Vector& u,
                   const IntegrationType it) override {
      return this->implementIntegrate(e, tr, u, it);
    }
    void updateResidual(mfem::Vector& Fe,
                        const mfem::FiniteElement& e,
                        mfem::ElementTransformation& tr,
                        const mfem::Vector& u) override {
      this->implementUpdateResidual(Fe, e, tr, u);
    }
    void updateJacobian(mfem::DenseMatrix& Ke,
                        const mfem::FiniteElement& e,
                        mfem::ElementTransformation& tr,
                        const mfem::Vector&) override {
      this->implementUpdateJacobian(Ke, e, tr);
    }
    void computeInnerForces(mfem::Vector& Fe,
                            const mfem::FiniteElement& e,
                            mfem::ElementTransformation& tr) override {
      this->implementComputeInnerForces(Fe, e, tr);
    }
    RotationMatrix getRotationMatrix(const size_type) const {
      return RotationMatrix{};
    }
    void rotateGradients(std::span<real>, const RotationMatrix&) {}
    std::span<const real> rotateThermodynamicForces(std::span<const real> s,
                                                    const RotationMatrix&) {
      return s;
    }
    void rotateTangentOperatorBlocks(std::span<real>, const RotationMatrix&) {}
    /*!
     * \brief update the gradients with the contribution of the given node
     * \param[in, out] g: gradients
     * \param[in] u: nodal displacements
     * \param[in] N: values of the shape functions
     * \param[in] dN: derivatives of the shape functions
     * \param[in] ni: node index
     * \param[in] r: radius of the integration point
     */
    void updateGradients(std::span<real>& g,
                         const mfem::Vector& u,
                         const mfem::Vector& N,
                         const mfem::DenseMatrix& dN,
                         const size_type ni,
                         const real r) {
      if (ni == 0) {
        this->gradients_radii.push_back(r);
      }
      const auto nnodes = dN.NumRows();
      static_cast<void>(N);
      g[0] += u[ni] * dN(ni, 0);
      if (g.size() > 1) {
        g[1] += u[ni + nnodes] * dN(ni, 1);
      }
    }
    /*!
     * \brief update the inner forces of the given node with the contribution of
     * the stress of an integration point
     * \param[in, out] Fe: inner forces
     * \param[in] s: stress
     * \param[in] N: values of the shape functions
     * \param[in] dN: derivatives of the shape functions
     * \param[in] w: weight of the integration point
     * \param[in] ni: node index
     * \param[in] r: radius of the integration point
     */
    void updateInnerForces(mfem::Vector& Fe,
                           const std::span<const real>& s,
                           const mfem::Vector& N,
                           const mfem::DenseMatrix& dN,
                           const real w,
                           const size_type ni,
                           const real r) {
      if (ni == 0) {
        this->inner_forces_radii.push_back(r);
        this->inner_forces_shapes.emplace_back(N.GetData(),
                                               N.GetData() + N.Size());
      }
      const auto nnodes = dN.NumRows();
      static_cast<void>(s);
      static_cast<void>(w);
      Fe[ni] += dN(ni, 0);
      if (Fe.Size() > static_cast<int>(nnodes)) {
        Fe[ni + nnodes] += dN(ni, 1);
      }
    }
    /*!
     * \brief update the stiffness matrix of the given node with the
     * contribution of the consistent tangent operator of an integration point
     * \param[in, out] Ke: stiffness matrix
     * \param[in] Kip: consistent tangent operator of the integration point
     * \param[in] N: values of the shape functions
     * \param[in] dN: derivatives of the shape functions
     * \param[in] w: weight of the integration point
     * \param[in] ni: node index
     * \param[in] r: radius of the integration point
     */
    void updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                               const std::span<const real>& Kip,
                               const mfem::Vector& N,
                               const mfem::DenseMatrix& dN,
                               const real w,
                               const size_type ni,
                               const real r) {
      if (ni == 0) {
        this->stiffness_matrix_radii.push_back(r);
      }
      const auto nnodes = dN.NumRows();
      static_cast<void>(Kip);
      static_cast<void>(N);
      static_cast<void>(w);
      if (Ke.NumRows() > static_cast<int>(nnodes)) {
        Ke(ni, ni) += dN(ni, 0) * dN(ni, 0);
      }
    }
    //! \brief radii given to updateGradients
    std::vector<real> gradients_radii;
    //! \brief radii given to updateInnerForces
    std::vector<real> inner_forces_radii;
    //! \brief values of the shape functions given to updateInnerForces
    std::vector<std::vector<real>> inner_forces_shapes;
    //! \brief radii given to updateStiffnessMatrix
    std::vector<real> stiffness_matrix_radii;
    //! \brief destructor
    ~RadiusTestStandardBehaviourIntegrator() override = default;

   private:
    /*!
     * \brief build the quadrature space for the given material
     * \param[in] fed: finite element discretization
     * \param[in] m: material attribute
     * \return the partial quadrature space
     */
    static PartialQuadratureSpace buildQuadratureSpace(
        const FiniteElementDiscretization& fed, const size_type m) {
      auto selector = [](const mfem::FiniteElement& e,
                         const mfem::ElementTransformation& tr)
          -> const mfem::IntegrationRule& {
        return mfem::IntRules.Get(e.GetGeomType(), 2 * tr.OrderGrad(&e));
      };  // end of selector
      return PartialQuadratureSpace(
          fed, LocationIdentifier{MaterialIdentifier{m}}, selector);
    }  // end of buildQuadratureSpace
  };

  /*!
   * \brief a behaviour integrator deriving from
   * `FBarBehaviourIntegratorCRTPBase` used to check that the radius of the
   * integration points and the shape functions are given to the methods of the
   * integrator
   */
  struct RadiusTestFBarBehaviourIntegrator final
      : FBarBehaviourIntegratorCRTPBase<RadiusTestFBarBehaviourIntegrator,
                                        Hypothesis::PLANESTRAIN> {
    //! \brief a dummy structure
    struct RotationMatrix {};
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] m: material attribute
     * \param[in] b_ptr: behaviour
     */
    RadiusTestFBarBehaviourIntegrator(const FiniteElementDiscretization& fed,
                                      const size_type m,
                                      std::unique_ptr<const Behaviour> b_ptr)
        : FBarBehaviourIntegratorCRTPBase<RadiusTestFBarBehaviourIntegrator,
                                          Hypothesis::PLANESTRAIN>(
              buildQuadratureSpace(fed, m), std::move(b_ptr)) {}
    const mfem::IntegrationRule& getIntegrationRule(
        const mfem::FiniteElement& e,
        const mfem::ElementTransformation& tr) const override {
      return mfem::IntRules.Get(e.GetGeomType(), 2 * tr.OrderGrad(&e));
    }
    bool integrate(const mfem::FiniteElement& e,
                   mfem::ElementTransformation& tr,
                   const mfem::Vector& u,
                   const IntegrationType it) override {
      return this->implementIntegrate(e, tr, u, it);
    }
    void updateResidual(mfem::Vector& Fe,
                        const mfem::FiniteElement& e,
                        mfem::ElementTransformation& tr,
                        const mfem::Vector& u) override {
      this->implementUpdateResidual(Fe, e, tr, u);
    }
    void updateJacobian(mfem::DenseMatrix& Ke,
                        const mfem::FiniteElement& e,
                        mfem::ElementTransformation& tr,
                        const mfem::Vector& u) override {
      this->implementUpdateJacobian(Ke, e, tr, u);
    }
    void computeInnerForces(mfem::Vector& Fe,
                            const mfem::FiniteElement& e,
                            mfem::ElementTransformation& tr) override {
      this->implementComputeInnerForces(Fe, e, tr);
    }
    RotationMatrix getRotationMatrix(const size_type) const {
      return RotationMatrix{};
    }
    void rotateGradients(std::span<real>, const RotationMatrix&) {}
    std::span<const real> rotateThermodynamicForces(std::span<const real> s,
                                                    const RotationMatrix&) {
      return s;
    }
    void rotateTangentOperatorBlocks(std::span<real>, const RotationMatrix&) {}
    /*!
     * \brief update the deformation gradient with the contribution of the given
     * node
     * \param[in, out] g: deformation gradient
     * \param[in] u: nodal displacements
     * \param[in] N: values of the shape functions
     * \param[in] dN: derivatives of the shape functions
     * \param[in] ni: node index
     * \param[in] r: radius of the integration point
     */
    void updateGradients(std::span<real>& g,
                         const mfem::Vector& u,
                         const mfem::Vector& N,
                         const mfem::DenseMatrix& dN,
                         const size_type ni,
                         const real r) {
      if (ni == 0) {
        this->gradients_radii.push_back(r);
      }
      const auto nnodes = dN.NumRows();
      static_cast<void>(N);
      g[0] += u[ni] * dN(ni, 0);
      if (g.size() > 1) {
        g[1] += u[ni + nnodes] * dN(ni, 1);
      }
    }
    /*!
     * \brief update the inner forces of the given node with the contribution of
     * the stress of an integration point
     * \param[in, out] Fe: inner forces
     * \param[in] s: stress
     * \param[in] N: values of the shape functions
     * \param[in] dN: derivatives of the shape functions
     * \param[in] w: weight of the integration point
     * \param[in] ni: node index
     * \param[in] r: radius of the integration point
     */
    void updateInnerForces(mfem::Vector& Fe,
                           const std::span<const real>& s,
                           const mfem::Vector& N,
                           const mfem::DenseMatrix& dN,
                           const real w,
                           const size_type ni,
                           const real r) {
      if (ni == 0) {
        this->inner_forces_radii.push_back(r);
        this->inner_forces_shapes.emplace_back(N.GetData(),
                                               N.GetData() + N.Size());
      }
      const auto nnodes = dN.NumRows();
      static_cast<void>(s);
      static_cast<void>(w);
      Fe[ni] += dN(ni, 0);
      if (Fe.Size() > static_cast<int>(nnodes)) {
        Fe[ni + nnodes] += dN(ni, 1);
      }
    }
    /*!
     * \brief update the stiffness matrix of the given node with the
     * contribution of the consistent tangent operator of an integration point
     * \param[in, out] Ke: stiffness matrix
     * \param[in] Kip: consistent tangent operator of the integration point
     * \param[in] N1: values of the shape functions associated with the rows
     * of the stiffness matrix
     * \param[in] dN1: derivatives of the shape functions associated with the
     * rows of the stiffness matrix
     * \param[in] N2: values of the shape functions associated with the
     * columns of the stiffness matrix
     * \param[in] dN2: derivatives of the shape functions associated with the
     * columns of the stiffness matrix
     * \param[in] w: weight of the integration point
     * \param[in] ni: node index
     * \param[in] r1: radius associated with the rows of the stiffness matrix
     * \param[in] r2: radius associated with the columns of the stiffness
     * matrix
     */
    void updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                               const std::span<const real>& Kip,
                               const mfem::Vector& N1,
                               const mfem::DenseMatrix& dN1,
                               const mfem::Vector& N2,
                               const mfem::DenseMatrix& dN2,
                               const real w,
                               const size_type ni,
                               const real r1,
                               const real r2) {
      if (ni == 0) {
        this->stiffness_matrix_radii.push_back(r1);
      }
      static_cast<void>(Kip);
      static_cast<void>(N1);
      static_cast<void>(dN1);
      static_cast<void>(N2);
      static_cast<void>(dN2);
      static_cast<void>(w);
      static_cast<void>(r2);
      if (Ke.NumRows() > static_cast<int>(dN1.NumRows())) {
        Ke(ni, ni) += dN1(ni, 0) * dN2(ni, 0);
      }
    }
    //! \brief radii given to updateGradients
    std::vector<real> gradients_radii;
    //! \brief radii given to updateInnerForces
    std::vector<real> inner_forces_radii;
    //! \brief values of the shape functions given to updateInnerForces
    std::vector<std::vector<real>> inner_forces_shapes;
    //! \brief radii given to updateStiffnessMatrix
    std::vector<real> stiffness_matrix_radii;
    //! \brief destructor
    ~RadiusTestFBarBehaviourIntegrator() override = default;

   private:
    /*!
     * \brief build the quadrature space for the given material
     * \param[in] fed: finite element discretization
     * \param[in] m: material attribute
     * \return the partial quadrature space
     */
    static PartialQuadratureSpace buildQuadratureSpace(
        const FiniteElementDiscretization& fed, const size_type m) {
      auto selector = [](const mfem::FiniteElement& e,
                         const mfem::ElementTransformation& tr)
          -> const mfem::IntegrationRule& {
        return mfem::IntRules.Get(e.GetGeomType(), 2 * tr.OrderGrad(&e));
      };  // end of selector
      return PartialQuadratureSpace(
          fed, LocationIdentifier{MaterialIdentifier{m}}, selector);
    }  // end of buildQuadratureSpace
  };

}  // end of namespace mfem_mgis

struct BehaviourIntegratorCRTPBaseTest final : public tfel::tests::TestCase {
  BehaviourIntegratorCRTPBaseTest()
      : tfel::tests::TestCase("MFEMMGIS", "BehaviourIntegratorCRTPBaseTest") {}
  tfel::tests::TestResult execute() override {
    this->testStandardBehaviourIntegrator();
    this->testFBarBehaviourIntegrator();
    return this->result;
  }

 private:
  /*!
   * \brief check that the radii and the shape functions given to the methods
   * of a behaviour integrator deriving from
   * `StandardBehaviourIntegratorCRTPBase` are the ones expected
   * \param[in] fed: finite element discretization
   */
  void checkStandardIntegrator(
      const mfem_mgis::FiniteElementDiscretization& fed) {
    using namespace mfem_mgis;
    using namespace mgis::behaviour;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    // the test integrator requires the radius of the integration points and
    // the shape functions for the inner forces
    const auto b = load(parameters.library, "IsotropicLinearElasticity",
                        Hypothesis::PLANESTRAIN);
    RadiusTestStandardBehaviourIntegrator bi(fed, 1,
                                             std::make_unique<Behaviour>(b));
    mgis::behaviour::setMaterialProperty(ctx, bi.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, bi.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, bi.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, bi.s1, "Temperature",
                                              293.15) |
        or_die;
    TFEL_TESTS_ASSERT(bi.setup(ctx, 0.0, 1.0));
    bi.setTimeIncrement(1.0);
    const auto& fes = fed.getFiniteElementSpace<false>();
    const auto ne = static_cast<size_type>(fes.GetNE());
    for (size_type i = 0; i != ne; ++i) {
      const auto& e = *(fes.GetFE(static_cast<int>(i)));
      auto& tr = *(fes.GetElementTransformation(static_cast<int>(i)));
      auto vdofs = mfem::Array<int>{};
      fes.GetElementVDofs(static_cast<int>(i), vdofs);
      auto u = mfem::Vector(vdofs.Size());
      for (int k = 0; k != u.Size(); ++k) {
        u[k] = 0.01 * (k + 1);
      }
      bi.gradients_radii.clear();
      bi.inner_forces_radii.clear();
      bi.inner_forces_shapes.clear();
      bi.stiffness_matrix_radii.clear();
      // expected radii of the integration points of the element
      const auto& ir = bi.getIntegrationRule(e, tr);
      auto expected_radii = std::vector<real>{};
      for (int j = 0; j != ir.GetNPoints(); ++j) {
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        expected_radii.push_back(getRadius(tr, ip));
      }
      // integration of the behaviour
      TFEL_TESTS_CHECK(bi.integrate(
          e, tr, u, IntegrationType::INTEGRATION_TANGENT_OPERATOR));
      TFEL_TESTS_CHECK(equal(bi.gradients_radii, expected_radii));
      // inner forces: the radius and the shape functions are given to the
      // integrator
      auto Fe = mfem::Vector{};
      bi.updateResidual(Fe, e, tr, u);
      TFEL_TESTS_CHECK(equal(bi.inner_forces_radii, expected_radii));
      TFEL_TESTS_CHECK(bi.inner_forces_shapes.size() == expected_radii.size());
      auto shape = mfem::Vector(e.GetDof());
      const auto nips = static_cast<size_type>(expected_radii.size());
      for (size_type j = 0; j != nips; ++j) {
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        e.CalcPhysShape(tr, shape);
        TFEL_TESTS_CHECK(
            equal(bi.inner_forces_shapes[j],
                  std::vector<real>(shape.GetData(),
                                    shape.GetData() + shape.Size())));
      }
      // jacobian: the radius is given to the integrator
      auto Ke = mfem::DenseMatrix{};
      bi.updateJacobian(Ke, e, tr, u);
      TFEL_TESTS_CHECK(equal(bi.stiffness_matrix_radii, expected_radii));
    }
  }  // end of checkStandardIntegrator
  /*!
   * \brief check that the radii and the shape functions given to the methods
   * of a behaviour integrator deriving from
   * `FBarBehaviourIntegratorCRTPBase` are the ones expected
   * \param[in] fed: finite element discretization
   */
  void checkFBarIntegrator(const mfem_mgis::FiniteElementDiscretization& fed) {
    using namespace mfem_mgis;
    using namespace mgis::behaviour;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    // the test integrator requires the radius of the integration points and
    // the shape functions for the inner forces
    auto opts = FiniteStrainBehaviourOptions{};
    opts.stress_measure = FiniteStrainBehaviourOptions::PK1;
    opts.tangent_operator = FiniteStrainBehaviourOptions::DPK1_DF;
    const auto b =
        load(opts, parameters.library, "SaintVenantKirchhoffElasticity",
             Hypothesis::PLANESTRAIN);
    RadiusTestFBarBehaviourIntegrator bi(fed, 1,
                                         std::make_unique<Behaviour>(b));
    // the mean value of the deformation gradient is the identity
    bi.getMaterial(ctx)->setMacroscopicGradients(
        std::array<real, 5u>{1, 1, 1, 0, 0});
    mgis::behaviour::setExternalStateVariable(ctx, bi.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, bi.s1, "Temperature",
                                              293.15) |
        or_die;
    TFEL_TESTS_ASSERT(bi.setup(ctx, 0.0, 1.0));
    bi.setTimeIncrement(1.0);
    const auto& fes = fed.getFiniteElementSpace<false>();
    const auto ne = static_cast<size_type>(fes.GetNE());
    for (size_type i = 0; i != ne; ++i) {
      const auto& e = *(fes.GetFE(static_cast<int>(i)));
      auto& tr = *(fes.GetElementTransformation(static_cast<int>(i)));
      auto vdofs = mfem::Array<int>{};
      fes.GetElementVDofs(static_cast<int>(i), vdofs);
      auto u = mfem::Vector(vdofs.Size());
      for (int k = 0; k != u.Size(); ++k) {
        u[k] = 0.01 * (k + 1);
      }
      bi.gradients_radii.clear();
      bi.inner_forces_radii.clear();
      bi.inner_forces_shapes.clear();
      bi.stiffness_matrix_radii.clear();
      // expected radii of the integration points of the element and of its
      // center
      const auto& ir = bi.getIntegrationRule(e, tr);
      auto expected_radii = std::vector<real>{};
      for (int j = 0; j != ir.GetNPoints(); ++j) {
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        expected_radii.push_back(getRadius(tr, ip));
      }
      const auto& ir0 = mfem::IntRules.Get(e.GetGeomType(), 0);
      const auto& ip0 = ir0.IntPoint(0);
      tr.SetIntPoint(&ip0);
      const auto center_radius = getRadius(tr, ip0);
      // integration of the behaviour: the radius of the center of the element
      // is given to updateGradients before the radii of the integration
      // points
      TFEL_TESTS_CHECK(bi.integrate(
          e, tr, u, IntegrationType::INTEGRATION_TANGENT_OPERATOR));
      auto expected = std::vector<real>{center_radius};
      expected.insert(expected.end(), expected_radii.begin(),
                      expected_radii.end());
      TFEL_TESTS_CHECK(equal(bi.gradients_radii, expected));
      // inner forces: the radius and the shape functions are given to the
      // integrator
      auto Fe = mfem::Vector{};
      bi.updateResidual(Fe, e, tr, u);
      TFEL_TESTS_CHECK(equal(bi.inner_forces_radii, expected_radii));
      TFEL_TESTS_CHECK(bi.inner_forces_shapes.size() == expected_radii.size());
      auto shape = mfem::Vector(e.GetDof());
      const auto nips = static_cast<size_type>(expected_radii.size());
      for (size_type j = 0; j != nips; ++j) {
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        e.CalcPhysShape(tr, shape);
        TFEL_TESTS_CHECK(
            equal(bi.inner_forces_shapes[j],
                  std::vector<real>(shape.GetData(),
                                    shape.GetData() + shape.Size())));
      }
      // jacobian: the radius is given to the integrator. The radius of the
      // center of the element is given to updateGradients before the radii of
      // the integration points, and two radii are given to
      // updateStiffnessMatrix for each integration point
      bi.gradients_radii.clear();
      auto Ke = mfem::DenseMatrix{};
      bi.updateJacobian(Ke, e, tr, u);
      expected.assign({center_radius});
      expected.insert(expected.end(), expected_radii.begin(),
                      expected_radii.end());
      TFEL_TESTS_CHECK(equal(bi.gradients_radii, expected));
      expected.clear();
      for (const auto r : expected_radii) {
        expected.push_back(r);
        expected.push_back(r);
      }
      TFEL_TESTS_CHECK(equal(bi.stiffness_matrix_radii, expected));
    }
  }  // end of checkFBarIntegrator
  /*!
   * \brief the radius of the integration points and the shape functions given
   * to a behaviour integrator deriving from
   * `StandardBehaviourIntegratorCRTPBase` are the ones expected
   */
  void testStandardBehaviourIntegrator() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    const auto ofed = construct<FiniteElementDiscretization>(
        ctx, mfem_mgis::Parameters{
                 {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
                 {"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", 1},
                 {"UnknownsSize", 2},
                 {"Parallel", false}});
    TFEL_TESTS_ASSERT(isValid(ofed));
    this->checkStandardIntegrator(*ofed);
  }  // end of testStandardBehaviourIntegrator
  /*!
   * \brief the radius of the integration points and the shape functions given
   * to a behaviour integrator deriving from
   * `FBarBehaviourIntegratorCRTPBase` are the ones expected
   */
  void testFBarBehaviourIntegrator() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    const auto ofed = construct<FiniteElementDiscretization>(
        ctx, mfem_mgis::Parameters{
                 {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
                 {"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", 1},
                 {"UnknownsSize", 2},
                 {"Parallel", false}});
    TFEL_TESTS_ASSERT(isValid(ofed));
    this->checkFBarIntegrator(*ofed);
  }  // end of testFBarBehaviourIntegrator
  /*!
   * \return true if the two vectors have the same size and close values
   * \param[in] v1: first vector
   * \param[in] v2: second vector
   */
  static bool equal(const std::vector<mfem_mgis::real>& v1,
                    const std::vector<mfem_mgis::real>& v2) noexcept {
    if (v1.size() != v2.size()) {
      return false;
    }
    const auto n = static_cast<mfem_mgis::size_type>(v1.size());
    for (mfem_mgis::size_type i = 0; i != n; ++i) {
      if (std::abs(v1[i] - v2[i]) > 1e-12) {
        return false;
      }
    }
    return true;
  }  // end of equal
};

TFEL_TESTS_GENERATE_PROXY(BehaviourIntegratorCRTPBaseTest,
                          "BehaviourIntegratorCRTPBaseTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.library, "-l", "--library", "Material library.");
  args.Parse();
  if ((!args.Good()) || (parameters.library == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("BehaviourIntegratorCRTPBaseTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}