/*!
 * \file   MFEMMGIS/Algorithms.ixx
 * \brief  This file implements the template functions declared in
 * `MFEMMGIS/Algorithms.hxx`
 * \author Thomas Helfer
 * \date   29/04/2025
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_ALGORITHMS_IXX
#define LIB_MFEM_MGIS_ALGORITHMS_IXX

namespace mfem_mgis {

  template <size_type N, QPEvaluatorConcept QPEvaluatorType>
  bool assign(Context& ctx,
              PartialQuadratureFunction& f,
              QPEvaluatorType e) requires(N > 0) {
    if (f.getPartialQuadratureSpace() != getSpace(e)) {
      return ctx.registerErrorMessage(
          "assign: unmatched quadrature spaces for the left hand side "
          "and the right hand side");
    }
    raise_if(f.getNumberOfComponents() != N,
             "assign: invalid number of components for the left hand side");
    raise_if(e.getNumberOfComponents() != N,
             "assign: invalid number of components for the right hand side");
    //
    if (!e.check(ctx)) {
      return false;
    }
    //
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto ne = qspace.getNumberOfIntegrationPoints();
    for (size_type i = 0; i != ne; ++i) {
      if constexpr (N == 1) {
        auto& v = f.getIntegrationPointValue(i);
        v = e(i);
      } else {
        auto lhs_values = f.template getIntegrationPointValues<N>(i);
        const auto& rhs_values = e(i);
        algorithm::copy<N>(rhs_values.begin(), rhs_values.end(),
                           lhs_values.begin());
      }
    }
    return true;
  }  // end of assign

  template <QPEvaluatorConcept QPEvaluatorType>
  bool assign(Context& ctx, PartialQuadratureFunction& f, QPEvaluatorType e) {
    raise_if(f.getPartialQuadratureSpace() != e.getPartialQuadratureSpace(),
             "assign: unmatched quadrature spaces for the left hand side "
             "and the right hand side");
    raise_if(f.getNumberOfComponents() != e.getNumberOfComponents(),
             "assign: unmatched number of components for the left hand side "
             "and the right hand side");
    //
    if (!e.check(ctx)) {
      return false;
    }
    //
    const auto& qspace = f.getPartialQuadratureSpace();
    const auto ne = qspace.getNumberOfIntegrationPoints();
    if (f.isScalar()) {
      using result_type = std::invoke_result_t<QPEvaluatorType, size_type>;
      if constexpr (std::same_as<std::decay_t<result_type>, real>) {
        for (size_type i = 0; i != ne; ++i) {
          auto& lhs_value = f.getIntegrationPointValue(i);
          lhs_value = e(i);
        }
      } else {
        for (size_type i = 0; i != ne; ++i) {
          f.getIntegrationPointValue(i) = *(e(i).begin());
        }
      }
    } else {
      for (size_type i = 0; i != ne; ++i) {
        auto lhs_values = f.getIntegrationPointValues(i);
        const auto& rhs_values = e(i);
        std::copy(rhs_values.begin(), rhs_values.end(), lhs_values.begin());
      }
    }
    return true;
  }  // end of assign

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_ALGORITHMS_IXX */
