/*!
 * \file   include/MFEMMGIS/AxisymmetricalUtilities.hxx
 * \brief  This file declares the functions shared by the integrals performed
 * under the axisymmetrical modelling hypotheses
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_AXISYMMETRICALUTILITIES_HXX
#define LIB_MFEM_MGIS_AXISYMMETRICALUTILITIES_HXX

#include <numbers>
#include "MFEMMGIS/Config.hxx"

namespace mfem {

  // forward declarations
  class ElementTransformation;
  class FiniteElement;
  class IntegrationPoint;

}  // end of namespace mfem

namespace mfem_mgis {

  // forward declaration
  struct PartialQuadratureSpace;

  /*!
   * \brief return the circumference \f$ 2\pi r \f$ of a circle whose axis is
   * the z axis
   * \param[in] r: radius
   */
  [[nodiscard]] constexpr real getCircumference(const real r) noexcept {
    return 2 * std::numbers::pi_v<real> * r;
  }  // end of getCircumference

  /*!
   * \brief return the radius of an integration point, i.e. the first
   * coordinate of its position in the initial configuration
   * \param[in] tr: element transformation
   * \param[in] ip: integration point
   */
  [[nodiscard]] MFEM_MGIS_EXPORT real
  getRadius(mfem::ElementTransformation& tr,
            const mfem::IntegrationPoint& ip) noexcept;

  /*!
   * \brief return true if a partial quadrature space is defined with an
   * axisymmetrical modelling hypothesis
   * \param[in] s: partial quadrature space
   */
  [[nodiscard]] MFEM_MGIS_EXPORT bool isAxisymmetrical(
      const PartialQuadratureSpace& s) noexcept;

  /*!
   * \brief compute what the integration rule of a partial quadrature space
   * misses in the integrals of the shape functions of an element
   *
   * The integration rules of the behaviour integrators are chosen for the
   * integrals over the meridian plane. On segments of order 1 and on triangles
   * of order 1 and 2, they do not integrate exactly the product of a shape
   * function and of the radius:
   * the right hand side of a projection is then not consistent with the mass
   * matrix, and the projection of a uniform function is not uniform. The error
   * does not vanish with the size of the elements next to the axis.
   *
   * The correction associated with the shape function \f$ N_a \f$ is
   * \f[ \int_{\Omega_e} N_a\,2\pi r\,\mathrm{d}S - \sum_g w_g\,N_a(g) \f]
   * where \f$ w_g \f$ are the weights of the quadrature space. The first
   * integral is computed with the integration rule of the mass matrix.
   * Multiplied by the mean value of the function over the element and added to
   * the right hand side, the correction makes the projection of a uniform
   * function exact. The mean value over the element is not modified. If the
   * rule of the quadrature space integrates the measure of the element exactly,
   * the sum of the corrections vanishes and the integral of the function is not
   * modified either.
   *
   * \param[out] correction: correction for each shape function
   * \param[in, out] shape: storage for the values of the shape functions
   * \param[in] s: partial quadrature space
   * \param[in] e: finite element
   * \param[in] tr: element transformation
   * \return false if no correction is required, i.e. if the modelling
   * hypothesis is not axisymmetrical
   */
  [[nodiscard]] MFEM_MGIS_EXPORT bool computeProjectionCorrection(
      mfem::Vector& correction,
      mfem::Vector& shape,
      const PartialQuadratureSpace& s,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr);

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_AXISYMMETRICALUTILITIES_HXX */
