/*!
 * \file   include/MFEMMGIS/FBarBehaviourIntegratorCRTPBase.hxx
 * \brief  This file declares the `FBarBehaviourIntegratorCRTPBase` class
 * \author Thomas Helfer
 * \date   14/12/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_ISOTROPICFBARBEHAVIOURINTEGRATORCRTPBASE_HXX
#define LIB_MFEM_MGIS_ISOTROPICFBARBEHAVIOURINTEGRATORCRTPBASE_HXX

#include <mfem/linalg/densemat.hpp>
#include "MFEMMGIS/BehaviourIntegratorBase.hxx"

namespace mfem_mgis {

  /*!
   * \brief a base class for FBar behaviour integrators, factorizing code by
   * static polymorphism using the CRTP idiom.
   *
   * This class provides a way to optimise dynamic memory allocations.
   *
   * The `Child` class must provide:
   *
   * - a method called `getIntegrationRule`
   * - a method called `updateGradients`
   * - a method called `updateInnerForces`
   * - a method called `updateStiffnessMatrix`
   * - a method called `getRotationMatrix`
   * - a method called `rotateGradients`
   * - a method called `rotateThermodynamicForces`
   * - a method called `rotateTangentOperatorBlocks`
   *
   * The signatures of the methods called by this class depend on the
   * specialisation of the `BehaviourIntegratorTraits` class for the `Child`
   * class:
   *
   * - if `BehaviourIntegratorTraits<Child>::requiresRadius` is true, the
   *   methods `updateGradients`, `updateInnerForces` and
   *   `updateStiffnessMatrix` are given the radius of the integration point
   *   as their last argument. The radius is computed by the function
   *   `getRadius` of `MFEMMGIS/AxisymmetricalUtilities.hxx`. It is required
   *   by the behaviour laws defined under the axisymmetrical modelling
   *   hypotheses, which depend on the circumferential strain
   *   \f$ u_r / r \f$, where \f$ u_r \f$ is the radial displacement of the
   *   integration point and \f$ r \f$ its radius;
   * - if
   *   `BehaviourIntegratorTraits<Child>::innerForcesComputationRequiresShapeFunctions`
   *   is true, the method `updateInnerForces` is also given the values of the
   *   shape functions, before their derivatives.
   */
  template <typename Child, Hypothesis H>
  struct FBarBehaviourIntegratorCRTPBase : BehaviourIntegratorBase {
   protected:
    static_assert(((H == Hypothesis::PLANESTRAIN) ||
                   (H == Hypothesis::TRIDIMENSIONAL) ||
                   (H == Hypothesis::AXISYMMETRICAL)),
                  "invalid modelling hypothesis");
    /*!
     * \brief constructor
     * \param[in] s: quadrature space
     * \param[in] b_ptr: behaviour
     */
    FBarBehaviourIntegratorCRTPBase(const PartialQuadratureSpace& s,
                                    std::unique_ptr<const Behaviour> b_ptr);
    /*!
     * \brief integrate the mechanical behaviour over the time step
     *
     * If successful, the values of the stress, consistent tangent
     * operator and internal state variables are updated.
     *
     * \param[in] e: finite element
     * \param[in, out] tr: finite element transformation
     * \param[in] u: current estimate of the unknowns
     * \param[in] it: integration type
     * \return true on success
     */
    bool implementIntegrate(const mfem::FiniteElement& e,
                            mfem::ElementTransformation& tr,
                            const mfem::Vector& u,
                            const IntegrationType it);
    /*!
     * \brief compute the contribution of the element to the residual
     * \param[out] Fe: element contribution to the residual
     * \param[in] e: finite element
     * \param[in, out] tr: finite element transformation
     * \param[in] u: current estimation of the displacement field
     *
     * \note Thanks to the CRTP idiom, this implementation can call
     * the `updateInnerForces` method defined
     * in the derived class without a virtual call. This call may
     * even be inlined.
     * \note The implementation of the `updateResidual` in the
     * `Child` class trivially calls this method. This indirection is made to
     * control where the code associated to the `implementUpdateResidual` is
     * generated.
     */
    void implementUpdateResidual(mfem::Vector& Fe,
                                 const mfem::FiniteElement& e,
                                 mfem::ElementTransformation& tr,
                                 const mfem::Vector& u);
    /*!
     * \brief compute the contribution of the element to the jacobian
     *
     * \param[out] Ke: element stiffness matrix
     * \param[in] e: finite element
     * \param[in, out] tr: finite element transformation
     * \param[in] u: current estimate of the unknowns
     *
     * \note The implementation of the `updateJacobian` in the
     * `Child` class trivially calls this method. This indirection is made to
     * control where the code associated to the
     * `implementUpdateJacobian` is generated.
     */
    void implementUpdateJacobian(mfem::DenseMatrix& Ke,
                                 const mfem::FiniteElement& e,
                                 mfem::ElementTransformation& tr,
                                 const mfem::Vector& u);
    /*!
     * \brief compute the contribution of the element to the inner forces
     * \param[out] Fe: inner forces
     * \param[in] e: finite element
     * \param[in, out] tr: finite element transformation
     */
    void implementComputeInnerForces(mfem::Vector& Fe,
                                     const mfem::FiniteElement& e,
                                     mfem::ElementTransformation& tr);
    //! \brief destructor
    ~FBarBehaviourIntegratorCRTPBase() override;

#ifndef MFEM_THREAD_SAFE
   protected:
    /*!
     * \brief vector used to store the value of the shape functions at the
     * center of the element
     */
    mfem::Vector shape0;
    /*!
     * \brief matrix used to store the derivatives of the shape functions at the
     * center of the element
     */
    mfem::DenseMatrix dshape0;
    //! \brief vector used to store the value of the shape functions
    mfem::Vector shape;
    //! \brief matrix used to store the derivatives of the shape functions
    mfem::DenseMatrix dshape;
#endif

  };  // end of FBarBehaviourIntegratorCRTPBase

}  // end of namespace mfem_mgis

#include "MFEMMGIS/FBarBehaviourIntegratorCRTPBase.ixx"

#endif /* LIB_MFEM_MGIS_ISOTROPICFBARBEHAVIOURINTEGRATORCRTPBASE_HXX */
