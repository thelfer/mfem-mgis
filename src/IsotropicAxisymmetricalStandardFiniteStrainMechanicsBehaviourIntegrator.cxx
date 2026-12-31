/*!
 * \file
 * \brief  This file implements the
 * `IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator`
 * class
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      selectIntegrationRule(const mfem::FiniteElement& e,
                            const mfem::ElementTransformation& t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order + 1);
  }

  PartialQuadratureSpace
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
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

  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator(
          const FiniteElementDiscretization& fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      : StandardBehaviourIntegratorCRTPBase<
            IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator>(
            buildQuadratureSpace(throwing, fed, m), std::move(b_ptr)) {
    this->checkIfAFiniteStrainBehaviourIsDeclared(throwing);
    this->checkBehaviourSymmetry(throwing, Behaviour::ISOTROPIC);
    this->checkHypothesis(throwing, Hypothesis::AXISYMMETRICAL);
  }  // end of
     // IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator

  const mfem::IntegrationRule&
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      getIntegrationRule(const mfem::FiniteElement& e,
                         const mfem::ElementTransformation& t) const {
    return IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
        selectIntegrationRule(e, t);
  }
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      RotationMatrix
      IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
          getRotationMatrix(const size_type) const {
    return RotationMatrix{};
  }  // end of getRotationMatrix

  void IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      rotateGradients(std::span<real>, const RotationMatrix&) {
  }  // end of rotateGradients

  std::span<const real>
  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      rotateThermodynamicForces(std::span<const real> s,
                                const RotationMatrix&) {
    return s;
  }

  void IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      rotateTangentOperatorBlocks(std::span<real>, const RotationMatrix&) {}

  bool IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      integrate(const mfem::FiniteElement& e,
                mfem::ElementTransformation& tr,
                const mfem::Vector& u,
                const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      updateResidual(mfem::Vector& Fe,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector& u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      updateJacobian(mfem::DenseMatrix& Ke,
                     const mfem::FiniteElement& e,
                     mfem::ElementTransformation& tr,
                     const mfem::Vector&) {
    this->implementUpdateJacobian(Ke, e, tr);
  }  // end of updateJacobian

  void IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      computeInnerForces(mfem::Vector& Fe,
                         const mfem::FiniteElement& e,
                         mfem::ElementTransformation& tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator::
      ~IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator() =
          default;

}  // end of namespace mfem_mgis
