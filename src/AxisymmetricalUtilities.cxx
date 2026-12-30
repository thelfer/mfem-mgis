/*!
 * \file   src/AxisymmetricalUtilities.cxx
 * \brief  This file implements the functions shared by the integrals performed
 * under the axisymmetrical modelling hypotheses
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include "mfem/fem/fe.hpp"
#include "mfem/fem/eltrans.hpp"
#include "mfem/fem/intrules.hpp"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"

namespace mfem_mgis {

  real getRadius(mfem::ElementTransformation& tr,
                 const mfem::IntegrationPoint& ip) noexcept {
    auto values = std::array<real, 3>{};
    auto x = mfem::Vector{values.data(), 3};
    tr.Transform(ip, x);
    return values[0];
  }  // end of getRadius

  bool isAxisymmetrical(const PartialQuadratureSpace& s) noexcept {
    const auto h = s.getHypothesis();
    return isValid(h) && isAxisymmetrical(*h);
  }  // end of isAxisymmetrical

  bool computeProjectionCorrection(mfem::Vector& correction,
                                   mfem::Vector& shape,
                                   const PartialQuadratureSpace& s,
                                   const mfem::FiniteElement& e,
                                   mfem::ElementTransformation& tr) {
    if (!isAxisymmetrical(s)) {
      return false;
    }
    shape.SetSize(e.GetDof());
    correction.SetSize(e.GetDof());
    correction = 0.;
    const auto add = [&](const mfem::IntegrationRule& ir, const real c) {
      for (int i = 0; i != ir.GetNPoints(); ++i) {
        const auto& ip = ir.IntPoint(i);
        tr.SetIntPoint(&ip);
        e.CalcPhysShape(tr, shape);
        correction.Add(c * s.getIntegrationPointWeight(tr, ip), shape);
      }
    };
    // this rule must be the one of the mass matrix: the projection of a uniform
    // function is then exact even if the integrand is not a polynomial, e.g. on
    // a curved boundary
    add(mfem::IntRules.Get(e.GetGeomType(),
                           2 * e.GetOrder() + tr.Order() + tr.OrderW()),
        1);
    add(s.getIntegrationRule(e, tr), -1);
    return true;
  }  // end of computeProjectionCorrection

}  // end of namespace mfem_mgis
