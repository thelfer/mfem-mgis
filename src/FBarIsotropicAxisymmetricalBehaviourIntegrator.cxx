/*!
 * \file   src/FBarIsotropicAxisymmetricalBehaviourIntegrator.cxx
 * \brief  This file implements the
 * `FBarIsotropicAxisymmetricalBehaviourIntegrator` class
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/FBarIsotropicAxisymmetricalBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule&
  FBarIsotropicAxisymmetricalBehaviourIntegrator::selectIntegrationRule(
      const mfem::FiniteElement& e, const mfem::ElementTransformation& t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order);
  }

  PartialQuadratureSpace
  FBarIsotropicAxisymmetricalBehaviourIntegrator::buildQuadratureSpace(
      attributes::Throwing,
      const FiniteElementDiscretization& fed,
      const size_type m) {
    auto selector = [](const mfem::FiniteElement& e,
                       const mfem::ElementTransformation& tr)
        -> const mfem::IntegrationRule& {
      return selectIntegrationRule(e, tr);
    };  // end of selector
    return {fed, LocationIdentifier{MaterialIdentifier{m}}, selector};
  }  // end of buildQuadratureSpace

  FBarIsotropicAxisymmetricalBehaviourIntegrator::
      FBarIsotropicAxisymmetricalBehaviourIntegrator(
          const FiniteElementDiscretization& fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      : FBarBehaviourIntegratorCRTPBase<
            FBarIsotropicAxisymmetricalBehaviourIntegrator,
            Hypothesis::AXISYMMETRICAL>(buildQuadratureSpace(throwing, fed, m),
                                        std::move(b_ptr)) {
    this->checkIfAFiniteStrainBehaviourIsDeclared(throwing);
    this->checkBehaviourSymmetry(throwing, Behaviour::ISOTROPIC);
    this->checkHypothesis(throwing, Hypothesis::AXISYMMETRICAL);
  }  // end of
     // FBarIsotropicAxisymmetricalBehaviourIntegrator

  const mfem::IntegrationRule&
  FBarIsotropicAxisymmetricalBehaviourIntegrator::getIntegrationRule(
      const mfem::FiniteElement& e,
      const mfem::ElementTransformation& t) const {
    return FBarIsotropicAxisymmetricalBehaviourIntegrator::
        selectIntegrationRule(e, t);
  }

  FBarIsotropicAxisymmetricalBehaviourIntegrator::RotationMatrix
  FBarIsotropicAxisymmetricalBehaviourIntegrator::getRotationMatrix(
      const size_type) const {
    return RotationMatrix{};
  }  // end of getRotationMatrix

  bool FBarIsotropicAxisymmetricalBehaviourIntegrator::
      requiresCurrentSolutionForJacobianAssembly() const noexcept {
    return true;
  }  // end of requiresCurrentSolutionForJacobianAssembly

  void FBarIsotropicAxisymmetricalBehaviourIntegrator::rotateGradients(
      std::span<real>, const RotationMatrix&) {}  // end of rotateGradients

  std::span<const real>
  FBarIsotropicAxisymmetricalBehaviourIntegrator::rotateThermodynamicForces(
      std::span<const real> s, const RotationMatrix&) {
    return s;
  }

  void
  FBarIsotropicAxisymmetricalBehaviourIntegrator::rotateTangentOperatorBlocks(
      std::span<real>, const RotationMatrix&) {}

  bool FBarIsotropicAxisymmetricalBehaviourIntegrator::integrate(
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u,
      const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void FBarIsotropicAxisymmetricalBehaviourIntegrator::updateResidual(
      mfem::Vector& Fe,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void FBarIsotropicAxisymmetricalBehaviourIntegrator::updateJacobian(
      mfem::DenseMatrix& Ke,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u) {
    this->implementUpdateJacobian(Ke, e, tr, u);
  }  // end of updateJacobian

  void FBarIsotropicAxisymmetricalBehaviourIntegrator::computeInnerForces(
      mfem::Vector& Fe,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  FBarIsotropicAxisymmetricalBehaviourIntegrator::
      ~FBarIsotropicAxisymmetricalBehaviourIntegrator() = default;

}  // end of namespace mfem_mgis
