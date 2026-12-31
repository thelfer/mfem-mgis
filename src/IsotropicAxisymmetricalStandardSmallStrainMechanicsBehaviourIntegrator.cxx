/*!
 * \file
 * \brief  This file implements the
 * `IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator`
 * class
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      selectIntegrationRule(const mfem::FiniteElement& e,
                            const mfem::ElementTransformation& t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order + 1);
  }

  PartialQuadratureSpace
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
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

  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator(
          const FiniteElementDiscretization& fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      : StandardBehaviourIntegratorCRTPBase<
            IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator>(
            buildQuadratureSpace(throwing, fed, m), std::move(b_ptr)) {
    this->checkBehaviourSymmetry(throwing, Behaviour::ISOTROPIC);
    this->checkHypothesis(throwing, Hypothesis::AXISYMMETRICAL);
    this->checkBehaviourVariablesSizes(
        throwing, {.gradients_sizes = {4},
                   .thermodynamic_forces_sizes = {4},
                   .tangent_operator_blocks_sizes = {{4, 4}}});
  }  // end of
     // IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      getIntegrationRule(const mfem::FiniteElement& e,
                         const mfem::ElementTransformation& t) const {
    return IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
        selectIntegrationRule(e, t);
  }
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      RotationMatrix
      IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
          getRotationMatrix(const size_type) const {
    return RotationMatrix{};
  }  // end of getRotationMatrix

  void IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      rotateGradients(std::span<real>, const RotationMatrix&) {
  }  // end of rotateGradients

  std::span<const real>
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      rotateThermodynamicForces(std::span<const real> s,
                                const RotationMatrix&) {
    return s;
  }

  void IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      rotateTangentOperatorBlocks(std::span<real>, const RotationMatrix&) {}

  inline void
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      updateGradients(std::span<real>& g,
                      const mfem::Vector& u,
                      const mfem::Vector& N,
                      const mfem::DenseMatrix& dN,
                      const size_type ni,
                      const real r) noexcept {
    const auto Bi_0_0 = dN(ni, 0);
    const auto Bi_1_1 = dN(ni, 1);
    const auto Bi_2_0 = N(ni) / r;
    const auto Bi_3_0 = dN(ni, 1) * icste;
    const auto Bi_3_1 = dN(ni, 0) * icste;
    const auto nnodes = dN.NumRows();
    const auto u_0 = u[ni];
    const auto u_1 = u[ni + nnodes];
    g[0] += u_0 * Bi_0_0;
    g[1] += u_1 * Bi_1_1;
    g[2] += Bi_2_0 * u_0;
    g[3] += u_0 * Bi_3_0 + u_1 * Bi_3_1;
  }  // end of updateGradients

  inline void
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      updateInnerForces(mfem::Vector& Fe,
                        const std::span<const real>& s,
                        const mfem::Vector& N,
                        const mfem::DenseMatrix& dN,
                        const real w,
                        const size_type ni,
                        const real r) const noexcept {
    const auto Bi_0_0 = dN(ni, 0);
    const auto Bi_1_1 = dN(ni, 1);
    const auto Bi_2_0 = N(ni) / r;
    const auto Bi_3_0 = dN(ni, 1) * icste;
    const auto Bi_3_1 = dN(ni, 0) * icste;
    const auto nnodes = dN.NumRows();
    const auto ni_0 = ni;
    const auto ni_1 = ni + nnodes;
    Fe[ni_0] += w * (s[2] * Bi_2_0 + s[3] * Bi_3_0 + s[0] * Bi_0_0);
    Fe[ni_1] += w * (Bi_3_1 * s[3] + Bi_1_1 * s[1]);
  }  // end of updateInnerForces

  inline void
  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                            const std::span<const real>& Kip,
                            const mfem::Vector& N,
                            const mfem::DenseMatrix& dN,
                            const real w,
                            const size_type ni,
                            const real r) const noexcept {
    const auto nnodes = dN.NumRows();
    const auto Bi_0_0 = dN(ni, 0);
    const auto Bi_1_1 = dN(ni, 1);
    const auto Bi_2_0 = N(ni) / r;
    const auto Bi_3_0 = dN(ni, 1) * icste;
    const auto Bi_3_1 = dN(ni, 0) * icste;
    const auto ni_0 = ni;
    const auto ni_1 = ni + nnodes;
    for (size_type nj = 0; nj != nnodes; ++nj) {
      const auto Bj_0_0 = dN(nj, 0);
      const auto Bj_1_1 = dN(nj, 1);
      const auto Bj_2_0 = N(nj) / r;
      const auto Bj_3_0 = dN(nj, 1) * icste;
      const auto Bj_3_1 = dN(nj, 0) * icste;
      const auto nj_0 = nj;
      const auto nj_1 = nj + nnodes;
      Ke(ni_0, nj_0) +=
          w * (Bi_0_0 * Kip[2] * Bj_2_0 + Bj_3_0 * Bi_2_0 * Kip[11] +
               Bj_0_0 * Bi_3_0 * Kip[12] + Bi_3_0 * Kip[14] * Bj_2_0 +
               Bj_3_0 * Bi_3_0 * Kip[15] + Bj_0_0 * Bi_2_0 * Kip[8] +
               Kip[3] * Bj_3_0 * Bi_0_0 + Kip[0] * Bj_0_0 * Bi_0_0 +
               Kip[10] * Bi_2_0 * Bj_2_0);
      Ke(ni_0, nj_1) +=
          w * (Kip[1] * Bj_1_1 * Bi_0_0 + Bj_3_1 * Bi_3_0 * Kip[15] +
               Kip[13] * Bj_1_1 * Bi_3_0 + Bi_2_0 * Bj_3_1 * Kip[11] +
               Kip[3] * Bj_3_1 * Bi_0_0 + Bi_2_0 * Bj_1_1 * Kip[9]);
      Ke(ni_1, nj_0) +=
          w * (Kip[14] * Bj_2_0 * Bi_3_1 + Bj_0_0 * Kip[4] * Bi_1_1 +
               Bj_0_0 * Bi_3_1 * Kip[12] + Bj_2_0 * Kip[6] * Bi_1_1 +
               Bj_3_0 * Bi_3_1 * Kip[15] + Bj_3_0 * Kip[7] * Bi_1_1);
      Ke(ni_1, nj_1) +=
          w * (Bj_3_1 * Bi_3_1 * Kip[15] + Bj_1_1 * Kip[5] * Bi_1_1 +
               Kip[13] * Bj_1_1 * Bi_3_1 + Kip[7] * Bj_3_1 * Bi_1_1);
    }  // end of for (size_type nj = 0; nj != nnodes; ++nj)
  }  // end of updateStiffnessMatrix

  bool IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      integrate(const mfem::FiniteElement& e,
                mfem::ElementTransformation& tr,
                const mfem::Vector& u,
                const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      updateResidual(mfem::Vector& Fe,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector& u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      updateJacobian(mfem::DenseMatrix& Ke,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector&) {
    this->implementUpdateJacobian(Ke, e, tr);
  }  // end of updateJacobian

  void IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      computeInnerForces(mfem::Vector& Fe,
                         const mfem::FiniteElement& e,
                         mfem::ElementTransformation& tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator::
      ~IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator() =
          default;

}  // end of namespace mfem_mgis
