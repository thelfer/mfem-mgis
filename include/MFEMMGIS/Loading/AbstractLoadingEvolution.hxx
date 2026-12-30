/*!
 * \file   include/MFEMMGIS/Loading/AbstractLoadingEvolution.hxx
 * \brief  This file declares the `AbstractLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_ABSTRACTLOADINGEVOLUTION_HXX
#define LIB_MFEM_MGIS_LOADING_ABSTRACTLOADINGEVOLUTION_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief abstract class describing a loading whose value depends on time
   *
   * A loading evolution provides the value of a physical quantity, e.g. a
   * displacement or a pressure, as a function of time. Concrete
   * implementations are provided by `DataLoadingEvolution`, which
   * interpolates a set of time/value pairs, and `FormulaLoadingEvolution`,
   * which evaluates a mathematical formula.
   * \see DataLoadingEvolution
   * \see FormulaLoadingEvolution
   * \see LoadingEvolutionFactory
   */
  struct MFEM_MGIS_EXPORT AbstractLoadingEvolution {
    /*!
     * \brief get the value of the loading at the given time
     * \param[in, out] ctx: execution context
     * \param[in] t: time
     * \return the value of the loading at time `t`, empty on failure
     */
    [[nodiscard]] virtual std::optional<real> getValue(
        Context& ctx, const real t) const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractLoadingEvolution() noexcept;
  };  // end of struct AbstractLoadingEvolution

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_ABSTRACTLOADINGEVOLUTION_HXX */