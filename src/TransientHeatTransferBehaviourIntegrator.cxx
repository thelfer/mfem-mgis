/*!
 * \file   src/TransientHeatTransferBehaviourIntegrator.cxx
 * \brief  This file implements the `TransientHeatTransferBehaviourIntegrator`
 * class
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/TransientHeatTransferBehaviourIntegrator.hxx"

namespace mfem_mgis {

  const mfem::IntegrationRule &
  TransientHeatTransferBehaviourIntegrator::selectIntegrationRule(
      const mfem::FiniteElement &e, const mfem::ElementTransformation &t) {
    const auto order = 2 * t.OrderGrad(&e);
    return mfem::IntRules.Get(e.GetGeomType(), order);
  }

  PartialQuadratureSpace
  TransientHeatTransferBehaviourIntegrator::buildQuadratureSpace(
      attributes::Throwing,
      const FiniteElementDiscretization &fed,
      const size_type m,
      const std::unique_ptr<const Behaviour> &b_ptr) {
    auto selector = [](const mfem::FiniteElement &e,
                       const mfem::ElementTransformation &tr)
        -> const mfem::IntegrationRule & {
      return selectIntegrationRule(e, tr);
    };  // end of selector
    // a null behaviour is refused by the constructor of the base class
    const auto h = isValid(b_ptr) ? std::make_optional(b_ptr->hypothesis)
                                  : std::optional<Hypothesis>{};
    return {fed, LocationIdentifier{MaterialIdentifier{m}}, selector, h};
  }  // end of buildQuadratureSpace

  TransientHeatTransferBehaviourIntegrator::
      TransientHeatTransferBehaviourIntegrator(
          const FiniteElementDiscretization &fed,
          const size_type m,
          std::unique_ptr<const Behaviour> b_ptr)
      // the braces ensure that the quadrature space is built first
      : StandardBehaviourIntegratorCRTPBase<
            TransientHeatTransferBehaviourIntegrator>{
            buildQuadratureSpace(throwing, fed, m, b_ptr), std::move(b_ptr)} {
    this->checkBehaviourSymmetry(throwing, Behaviour::ISOTROPIC);
    this->checkBehaviourVariablesSizes(
        throwing, {.gradients_sizes = {1},
                   .thermodynamic_forces_sizes = {1},
                   .tangent_operator_blocks_sizes = {{1, 1}}});
  }  // end of
     // TransientHeatTransferBehaviourIntegrator

  const mfem::IntegrationRule &
  TransientHeatTransferBehaviourIntegrator::getIntegrationRule(
      const mfem::FiniteElement &e,
      const mfem::ElementTransformation &t) const {
    return TransientHeatTransferBehaviourIntegrator::selectIntegrationRule(e,
                                                                           t);
  }
  TransientHeatTransferBehaviourIntegrator::RotationMatrix
  TransientHeatTransferBehaviourIntegrator::getRotationMatrix(
      const size_type) const {
    return RotationMatrix{};
  }  // end of getRotationMatrix

  void TransientHeatTransferBehaviourIntegrator::rotateGradients(
      std::span<real>, const RotationMatrix &) {}  // end of rotateGradients

  std::span<const real>
  TransientHeatTransferBehaviourIntegrator::rotateThermodynamicForces(
      std::span<const real> s, const RotationMatrix &) {
    return s;
  }

  void TransientHeatTransferBehaviourIntegrator::rotateTangentOperatorBlocks(
      std::span<real>, const RotationMatrix &) {}

  inline void TransientHeatTransferBehaviourIntegrator::updateGradients(
      std::span<real> &g,
      const mfem::Vector &T,
      const mfem::Vector &N,
      const size_type ni) noexcept {
    g[0] += T[ni] * N[ni];
  }  // end of updateGradients

  inline void TransientHeatTransferBehaviourIntegrator::updateInnerForces(
      mfem::Vector &Fe,
      const std::span<const real> &s,
      const mfem::Vector &N,
      const real w,
      const size_type ni) const noexcept {
    Fe[ni] += w * s[0] * N[ni];
  }  // end of updateInnerForces

  inline void TransientHeatTransferBehaviourIntegrator::updateStiffnessMatrix(
      mfem::DenseMatrix &Ke,
      const std::span<const real> &Kip,
      const mfem::Vector &N,
      const real w,
      const size_type ni) const noexcept {
    const auto Ni = N[ni];
    const auto nnodes = N.Size();
    for (size_type nj = 0; nj != nnodes; ++nj) {
      const auto Nj = N[nj];
      Ke(ni, nj) += w * Kip[0] * Ni * Nj;
    }
  }  // end of updateStiffnessMatrix

  bool TransientHeatTransferBehaviourIntegrator::integrate(
      const mfem::FiniteElement &e,
      mfem::ElementTransformation &tr,
      const mfem::Vector &u,
      const IntegrationType it) {
    return this->implementIntegrate(e, tr, u, it);
  }  // end of integrate

  void TransientHeatTransferBehaviourIntegrator::updateResidual(
      mfem::Vector &Fe,
      const mfem::FiniteElement &e,
      mfem::ElementTransformation &tr,
      const mfem::Vector &u) {
    this->implementUpdateResidual(Fe, e, tr, u);
  }  // end of updateResidual

  void TransientHeatTransferBehaviourIntegrator::updateJacobian(
      mfem::DenseMatrix &Ke,
      const mfem::FiniteElement &e,
      mfem::ElementTransformation &tr,
      const mfem::Vector &) {
    this->implementUpdateJacobian(Ke, e, tr);
  }  // end of updateJacobian

  void TransientHeatTransferBehaviourIntegrator::computeInnerForces(
      mfem::Vector &Fe,
      const mfem::FiniteElement &e,
      mfem::ElementTransformation &tr) {
    this->implementComputeInnerForces(Fe, e, tr);
  }  // end of computeInnerForces

  TransientHeatTransferBehaviourIntegrator::
      ~TransientHeatTransferBehaviourIntegrator() = default;

}  // end of namespace mfem_mgis
