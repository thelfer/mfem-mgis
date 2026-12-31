/*!
 * \file   include/MFEMMGIS/FBarIsotropicTridimensionalBehaviourIntegrator.hxx
 * \brief  This file declares the
 * `FBarIsotropicTridimensionalBehaviourIntegrator` class
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_ISOTROPICTRIDIMENSIONALBEHAVIOURINTEGRATOR_HXX
#define LIB_MFEM_MGIS_ISOTROPICTRIDIMENSIONALBEHAVIOURINTEGRATOR_HXX

#include <array>
#include <mfem/linalg/densemat.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/BehaviourIntegratorTraits.hxx"
#include "MFEMMGIS/FBarBehaviourIntegratorCRTPBase.hxx"
#include "MFEMMGIS/TridimensionalStandardFiniteStrainMechanicsBehaviourIntegratorBase.hxx"

namespace mfem_mgis {

  // forward declaration
  struct FiniteElementDiscretization;

  // forward declaration
  struct FBarIsotropicTridimensionalBehaviourIntegrator;

  /*!
   * \brief specialisation of the `BehaviourIntegratorTraits` class for the
   * `FBarIsotropicTridimensionalBehaviourIntegrator` behaviour integrator
   */
  template <>
  struct BehaviourIntegratorTraits<
      FBarIsotropicTridimensionalBehaviourIntegrator> {
    //! \brief number of components of the unknowns
    static constexpr size_type unknownsSize = 3;
    //! \brief if the computation of the gradients requires the shape functions
    static constexpr bool gradientsComputationRequiresShapeFunctions = false;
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
    static constexpr bool requiresRadius = false;
    /*!
     * \brief if the inner forces computation requires the shape functions
     */
    static constexpr bool
        innerForcesComputationRequiresShapeFunctions = false;
  };  // end of struct BehaviourIntegratorTraits<>

  /*!
   * \brief FBar behaviour integrator for isotropic finite strain mechanical
   * behaviours under the tridimensional hypothesis
   */
  struct MFEM_MGIS_EXPORT FBarIsotropicTridimensionalBehaviourIntegrator
      : FBarBehaviourIntegratorCRTPBase<
            FBarIsotropicTridimensionalBehaviourIntegrator,
            Hypothesis::TRIDIMENSIONAL>,
        TridimensionalStandardFiniteStrainMechanicsBehaviourIntegratorBase {
    //! \brief a dummy structure
    struct RotationMatrix {};
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization.
     * \param[in] m: material attribute.
     * \param[in] b_ptr: behaviour
     */
    FBarIsotropicTridimensionalBehaviourIntegrator(
        const FiniteElementDiscretization &fed,
        const size_type m,
        std::unique_ptr<const Behaviour> b_ptr);
    /*!
     * \brief get the rotation matrix at the given integration point
     * \return the rotation matrix associated with the given integration
     * point
     * \param[in] i: offset of the integration point
     */
    inline RotationMatrix getRotationMatrix(const size_type i) const;

    /*!
     * \brief rotate the gradients in the material frame
     * \param[in, out] g: gradients
     * \param[in] r: rotation matrix
     * \note does nothing
     */
    inline void rotateGradients(std::span<real> g, const RotationMatrix &r);

    /*!
     * \brief rotate the thermodynamic forces in the global frame
     * \param[in] s: thermodynamic forces
     * \param[in] r: rotation matrix
     * \return the thermodynamic forces in the global frame
     * \note returns s unchanged
     */
    inline std::span<const real> rotateThermodynamicForces(
        std::span<const real> s, const RotationMatrix &r);

    /*!
     * \brief rotate the tangent operator blocks in the global frame
     * \param[in, out] Kip: tangent operator blocks
     * \param[in] r: rotation matrix
     * \note does nothing
     */
    inline void rotateTangentOperatorBlocks(std::span<real> Kip,
                                            const RotationMatrix &r);
    //
    const mfem::IntegrationRule &getIntegrationRule(
        const mfem::FiniteElement &e,
        const mfem::ElementTransformation &tr) const override;
    bool integrate(const mfem::FiniteElement &e,
                   mfem::ElementTransformation &tr,
                   const mfem::Vector &u,
                   const IntegrationType it) override;
    void updateResidual(mfem::Vector &Fe,
                        const mfem::FiniteElement &e,
                        mfem::ElementTransformation &tr,
                        const mfem::Vector &u) override;
    void updateJacobian(mfem::DenseMatrix &Ke,
                        const mfem::FiniteElement &e,
                        mfem::ElementTransformation &tr,
                        const mfem::Vector &u) override;
    void computeInnerForces(mfem::Vector &Fe,
                            const mfem::FiniteElement &e,
                            mfem::ElementTransformation &tr) override;
    /*!
     * \return true, the jacobian depends on the current solution through the
     * deformation gradient at the center of the element
     */
    [[nodiscard]] bool requiresCurrentSolutionForJacobianAssembly()
        const noexcept override;

    //! \brief destructor
    ~FBarIsotropicTridimensionalBehaviourIntegrator() override;

   protected:
    //! \brief allow the CRTP base class to access the protected members
    friend struct FBarBehaviourIntegratorCRTPBase<
        FBarIsotropicTridimensionalBehaviourIntegrator,
        Hypothesis::TRIDIMENSIONAL>;
    /*!
     * \brief select the integration rule for the given element and element
     * transformation
     * \param[in] e: element
     * \param[in] t: element transformation
     * \return the integration rule
     */
    static const mfem::IntegrationRule &selectIntegrationRule(
        const mfem::FiniteElement &e, const mfem::ElementTransformation &t);
    /*!
     * \brief build the quadrature space for the given material
     * \param[in] throwing: throwing attribute.
     * \param[in] fed: finite element discretization.
     * \param[in] m: material attribute.
     * \return the partial quadrature space
     */
    static PartialQuadratureSpace buildQuadratureSpace(
        attributes::Throwing throwing,
        const FiniteElementDiscretization &fed,
        const size_type m);
  };  // end of struct
      // FBarIsotropicTridimensionalBehaviourIntegrator

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_ISOTROPICTRIDIMENSIONALBEHAVIOURINTEGRATOR_HXX*/
