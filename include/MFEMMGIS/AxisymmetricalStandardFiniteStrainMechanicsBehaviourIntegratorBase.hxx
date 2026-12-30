/*!
 * \file
 * \brief  This file declares the
 * `AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase` class
 */

#ifndef LIB_MFEM_MGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_HXX
#define LIB_MFEM_MGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_HXX

#include <span>
#include <array>
#include <mfem/linalg/densemat.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class of the behaviour integrators for finite strain
   * mechanical behaviours under the axisymmetrical hypothesis
   */
  struct MFEM_MGIS_EXPORT
      AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase {
   protected:
    /*!
     * \brief update the deformation gradient with the contribution of the
     * given node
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
                         const real r) noexcept;
    /*!
     * \brief update the inner forces of the given node with
     * the contribution of the stress of an integration point.
     *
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
                           const real r) const noexcept;
    /*!
     * \brief update the stiffness matrix of the given node
     * with the contribution of the consistent tangent operator of an
     * integration point.
     *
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
                               const real r) const noexcept;
    /*!
     * \brief update the stiffness matrix of the given node
     * with the contribution of the consistent tangent operator of an
     * integration point.
     *
     * The rows of the stiffness matrix are driven by the geometry numbered 1
     * (values and derivatives of the shape functions, and radius of the
     * integration point) and its columns by the geometry numbered 2: the two
     * geometries differ for the terms which mix the integration points and
     * the center of the element, as it is the case for the FBar and
     * Faltus2026 regularisations.
     *
     * \param[in, out] Ke: stiffness matrix
     * \param[in] Kip: consistent tangent operator of the integration point
     * \param[in] N1: values of the shape functions, associated with the rows
     * of the stiffness matrix
     * \param[in] dN1: derivatives of the shape functions, associated with the
     * rows of the stiffness matrix
     * \param[in] N2: values of the shape functions, associated with the
     * columns of the stiffness matrix
     * \param[in] dN2: derivatives of the shape functions, associated with the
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
                               const real r2) const noexcept;
  };

}  // end of namespace mfem_mgis

#include "MFEMMGIS/AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase.ixx"

#endif /* LIB_MFEM_MGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_HXX*/