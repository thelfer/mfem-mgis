/*!
 * \file   MFEMMGIS/Algorithms.hxx
 * \brief  This file declares algorithms acting on partial quadrature functions
 * \author Thomas Helfer
 * \date   23/04/2025
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_ALGORITHMS_HXX
#define LIB_MFEM_MGIS_ALGORITHMS_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/QPEvaluator/QPEvaluator.hxx"

namespace mfem_mgis {

  /*!
   * \brief assign the evaluator to a partial quadrature function
   * \param[in, out] ctx: execution context
   * \param[out] lhs: left hand side
   * \param[in] e: right hand side
   * \return true on success
   */
  template <size_type N, QPEvaluatorConcept QPEvaluatorType>
  bool assign(Context& ctx,
              PartialQuadratureFunction& lhs,
              QPEvaluatorType e) requires(N > 0);
  /*!
   * \brief assign the evaluator to a partial quadrature function
   * \param[in, out] ctx: execution context
   * \param[out] lhs: left hand side
   * \param[in] e: right hand side
   * \return true on success
   */
  template <QPEvaluatorConcept QPEvaluatorType>
  bool assign(Context& ctx, PartialQuadratureFunction& lhs, QPEvaluatorType e);

  /*
  template <typename ValueType, typename BinaryOperator>
  ValueType reduce(ImmutablePartialQuadratureFunctionView f,
                   const ValueType init,
                   BinaryOperator op) {
    constexpr bool expects_scalar_function =
        requires(const real v, const ValueType& v2) {
      op(v, v2);
    };
    const auto ne =
        f.getPartialQuadratureSpace().getNumberOfIntegrationPoints();
    auto r = init;
    for (size_type i = 0; i != ne; ++i) {
      if constexpr (expects_scalar_function) {
        const auto v = f.getIntegrationPointValue(i);
        r = op(v, r);
      } else {
        const auto v = f.getIntegrationPointValues(i);
        r = op(v, r);
      }
    }
    return r;
  }
   */

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Algorithms.ixx"

#endif /* LIB_MFEM_MGIS_ALGORITHMS_HXX */
