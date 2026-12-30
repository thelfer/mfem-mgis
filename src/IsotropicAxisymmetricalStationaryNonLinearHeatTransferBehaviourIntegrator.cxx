/*!
 * \file
 * \brief  This file implements the
 * `IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator`
 * class
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      selectIntegrationRule(const mfem::FiniteElement& e,
                            const mfem::ElementTransformation& t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order + 1);
  }

  PartialQuadratureSpace
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      buildQuadratureSpace(attributes::Throwing,
                           const FiniteElementDiscretization& fed,
                           const size_type m) {
    auto selector = [](const mfem::FiniteElement& e,
                       const mfem::ElementTransformation& tr)
        -> const mfem::IntegrationRule& {
      return selectIntegrationRule(e, tr);
    };  // end of selector
    return PartialQuadratureSpace(fed,
                                  LocationIdentifier{MaterialIdentifier{m}},
                                  selector, Hypothesis::AXISYMMETRICAL);
  }  // end of buildQuadratureSpace

  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator(
          const FiniteElementDiscretization& fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      : StandardBehaviourIntegratorCRTPBase<
            IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator>(
            buildQuadratureSpace(throwing, fed, m), std::move(b_ptr)) {
    this->checkBehaviourSymmetry(throwing, Behaviour::ISOTROPIC);
    this->checkHypothesis(throwing, Hypothesis::AXISYMMETRICAL);
    this->checkBehaviourVariablesSizes(
        throwing, {.gradients_sizes = {2},
                   .thermodynamic_forces_sizes = {2},
                   .tangent_operator_blocks_sizes = {{2, 2}, {2, 1}}});
  }  // end of
     // IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      getIntegrationRule(const mfem::FiniteElement& e,
                         const mfem::ElementTransformation& t) const {
    return IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
        selectIntegrationRule(e, t);
  }

  bool
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      setup(Context& ctx, const real t, const real dt) noexcept {
    using MutableFieldHolder =
        mgis::behaviour::MaterialStateManager::MutableFieldHolder;
    if (!BehaviourIntegratorBase::setup(ctx, t, dt)) {
      return false;
    }
    const auto& pev = this->s1.external_state_variables.find("Temperature");
    if (pev == this->s1.external_state_variables.end()) {
      return ctx.registerErrorMessage(
          "external state variable 'Temperature' is not defined");
    }
    if (std::holds_alternative<std::monostate>(pev->second)) {
      return ctx.registerErrorMessage(
          "external state variable 'Temperature' is not initialized");
    } else if (std::holds_alternative<std::span<const real>>(pev->second)) {
      return ctx.registerErrorMessage(
          "external state variable 'Temperature' shall not be immutable");
    } else {
      if (!std::holds_alternative<MutableFieldHolder>(pev->second)) {
        return ctx.registerErrorMessage(
            "unsupported field holder for external state variable "
            "'Temperature'");
      }
      auto& value = std::get<MutableFieldHolder>(pev->second).value;
      if (std::holds_alternative<std::span<real>>(value)) {
        this->uesv = std::get<std::span<real>>(value).data();
      } else if (std::holds_alternative<std::vector<real>>(value)) {
        this->uesv = std::get<std::vector<real>>(value).data();
      } else {
        return ctx.registerErrorMessage(
            "external state variable 'Temperature' shall not be uniform");
      }
    }
    return true;
  }  // end of setup

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateExternalStateVariablesFromUnknownsValues(const mfem::Vector& u,
                                                     const mfem::Vector& N,
                                                     const size_type o) {
    auto& ev = this->uesv[o];
    ev = 0;
    for (size_type i = 0; i != u.Size(); ++i) {
      ev += u[i] * N[i];
    }
  }

  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      RotationMatrix
      IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
          getRotationMatrix(const size_type) const {
    return RotationMatrix{};
  }  // end of getRotationMatrix

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      rotateGradients(std::span<real>, const RotationMatrix&) {
  }  // end of rotateGradients

  std::span<const real>
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      rotateThermodynamicForces(std::span<const real> s,
                                const RotationMatrix&) {
    return s;
  }

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      rotateTangentOperatorBlocks(std::span<real>, const RotationMatrix&) {}

  inline void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateGradients(std::span<real>& g,
                      const mfem::Vector& u,
                      const mfem::DenseMatrix& dN,
                      const size_type ni) noexcept {
    const auto dNi_0 = dN(ni, 0);
    const auto dNi_1 = dN(ni, 1);
    const auto u_0 = u[ni];
    g[0] += u_0 * dNi_0;
    g[1] += u_0 * dNi_1;
  }  // end of updateGradients

  inline void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateInnerForces(mfem::Vector& Fe,
                        const std::span<const real>& s,
                        const mfem::DenseMatrix& dN,
                        const real w,
                        const size_type ni) const noexcept {
    const auto dNi_0 = dN(ni, 0);
    const auto dNi_1 = dN(ni, 1);
    Fe[ni] += w * (dNi_0 * s[0] + s[1] * dNi_1);
  }  // end of updateInnerForces

  inline void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                            const std::span<const real>& Kip,
                            const mfem::Vector& N,
                            const mfem::DenseMatrix& dN,
                            const real w,
                            const size_type ni) const noexcept {
    const auto nnodes = dN.NumRows();
    const auto dNi_0 = dN(ni, 0);
    const auto dNi_1 = dN(ni, 1);
    for (size_type nj = 0; nj != nnodes; ++nj) {
      const auto dNj_0 = dN(nj, 0);
      const auto dNj_1 = dN(nj, 1);
      Ke(ni, nj) += w * (dNj_0 * dNi_1 * Kip[2] + Kip[3] * dNj_1 * dNi_1 +
                         Kip[0] * dNj_0 * dNi_0 + dNi_0 * Kip[1] * dNj_1 +
                         (Kip[4] * dNi_0 + Kip[5] * dNi_1) * N[nj]);
    }  // end of for (size_type nj = 0; nj != nnodes; ++nj)
  }  // end of updateStiffnessMatrix

  bool
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      integrate(const mfem::FiniteElement& e,
                mfem::ElementTransformation& tr,
                const mfem::Vector& u,
                const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateResidual(mfem::Vector& Fe,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector& u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      updateJacobian(mfem::DenseMatrix& Ke,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector&) {
    this->implementUpdateJacobian(Ke, e, tr);
  }  // end of updateJacobian

  void
  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      computeInnerForces(mfem::Vector& Fe,
                         const mfem::FiniteElement& e,
                         mfem::ElementTransformation& tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator::
      ~IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator() =
          default;

}  // end of namespace mfem_mgis
