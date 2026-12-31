/*!
 * \file   src/FBarOrthotropicAxisymmetricalBehaviourIntegrator.cxx
 * \brief  This file implements the
 * `FBarOrthotropicAxisymmetricalBehaviourIntegrator` class
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/FBarOrthotropicAxisymmetricalBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule&
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::selectIntegrationRule(
      const mfem::FiniteElement& e, const mfem::ElementTransformation& t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order);
  }

  PartialQuadratureSpace
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::buildQuadratureSpace(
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

  FBarOrthotropicAxisymmetricalBehaviourIntegrator::
      FBarOrthotropicAxisymmetricalBehaviourIntegrator(
          const FiniteElementDiscretization& fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      : FBarBehaviourIntegratorCRTPBase<
            FBarOrthotropicAxisymmetricalBehaviourIntegrator,
            Hypothesis::AXISYMMETRICAL>(buildQuadratureSpace(throwing, fed, m),
                                        std::move(b_ptr)) {
    this->checkIfAFiniteStrainBehaviourIsDeclared(throwing);
    this->checkBehaviourSymmetry(throwing, Behaviour::ORTHOTROPIC);
    this->checkHypothesis(throwing, Hypothesis::AXISYMMETRICAL);
  }  // end of
     // FBarOrthotropicAxisymmetricalBehaviourIntegrator

  const mfem::IntegrationRule&
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::getIntegrationRule(
      const mfem::FiniteElement& e,
      const mfem::ElementTransformation& t) const {
    return FBarOrthotropicAxisymmetricalBehaviourIntegrator::
        selectIntegrationRule(e, t);
  }

  FBarOrthotropicAxisymmetricalBehaviourIntegrator::RotationMatrix
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::getRotationMatrix(
      const size_type i) const {
    return this->get_rotation_fct_ptr(this->r2D, this->r3D, i);
  }  // end of getRotationMatrix

  bool FBarOrthotropicAxisymmetricalBehaviourIntegrator::
      requiresCurrentSolutionForJacobianAssembly() const noexcept {
    return true;
  }  // end of requiresCurrentSolutionForJacobianAssembly

  void FBarOrthotropicAxisymmetricalBehaviourIntegrator::rotateGradients(
      std::span<real> g, const RotationMatrix& r) {
    this->b.rotate_gradients_ptr(g.data(), g.data(), r.data());
  }  // end of rotateGradients

  std::array<real, 5>
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::rotateThermodynamicForces(
      std::span<const real> s, const RotationMatrix& r) {
    std::array<real, 5> rs;
    std::copy(s.begin(), s.end(), rs.begin());
    this->b.rotate_thermodynamic_forces_ptr(rs.data(), rs.data(), r.data());
    return rs;
  }

  void
  FBarOrthotropicAxisymmetricalBehaviourIntegrator::rotateTangentOperatorBlocks(
      std::span<real> Kip, const RotationMatrix& r) {
    this->b.rotate_tangent_operator_blocks_ptr(Kip.data(), Kip.data(),
                                               r.data());
  }

  bool FBarOrthotropicAxisymmetricalBehaviourIntegrator::integrate(
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u,
      const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void FBarOrthotropicAxisymmetricalBehaviourIntegrator::updateResidual(
      mfem::Vector& Fe,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void FBarOrthotropicAxisymmetricalBehaviourIntegrator::updateJacobian(
      mfem::DenseMatrix& Ke,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr,
      const mfem::Vector& u) {
    this->implementUpdateJacobian(Ke, e, tr, u);
  }  // end of updateJacobian

  void FBarOrthotropicAxisymmetricalBehaviourIntegrator::computeInnerForces(
      mfem::Vector& Fe,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  FBarOrthotropicAxisymmetricalBehaviourIntegrator::
      ~FBarOrthotropicAxisymmetricalBehaviourIntegrator() = default;

}  // end of namespace mfem_mgis
