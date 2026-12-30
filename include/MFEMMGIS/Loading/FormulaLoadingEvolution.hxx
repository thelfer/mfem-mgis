/*!
 * \file   include/MFEMMGIS/Loading/FormulaLoadingEvolution.hxx
 * \brief  This file declares the `FormulaLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_FORMULALOADINGEVOLUTION_HXX
#define LIB_MFEM_MGIS_LOADING_FORMULALOADINGEVOLUTION_HXX

#include <optional>
#include "TFEL/Math/Evaluator.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  /*!
   * \brief loading evolution derived from a mathematical formula
   *
   * The value of the loading is provided by a formula, given by the
   * `Formula` parameter, which is interpreted using
   * `tfel::math::Evaluator`. The time is available through the variable
   * `t`, e.g. `t**2` or `sin(t)`. Additional variables can be provided
   * through the `Parameters` parameter, which is a dictionary associating
   * the name of a variable to its value; the name `t` is reserved for the
   * time. The formula is parsed when the loading evolution is built, so
   * that an invalid formula or an unknown variable is reported early.
   * \see LoadingEvolutionFactory
   */
  struct MFEM_MGIS_EXPORT FormulaLoadingEvolution : AbstractLoadingEvolution {
    /*!
     * \brief constructor from parameters
     * \param[in] params: parameters. The following parameters are accepted:
     * - `Formula`: formula defining the evolution of the loading. The time
     * is available through the variable `t` (required)
     * - `Parameters`: dictionary associating the names of the additional
     * variables used by the formula to their values. The name `t` is
     * reserved for the time
     * \warning an exception is thrown if the parameters are invalid, if the
     * formula cannot be parsed or if the formula uses a variable which is
     * neither `t` nor one of the additional variables
     * \see LoadingEvolutionFactory
     */
    FormulaLoadingEvolution(const Parameters& params);
    //! \brief deleted copy constructor
    FormulaLoadingEvolution(const FormulaLoadingEvolution&) = delete;
    //! \brief deleted copy assignment operator
    FormulaLoadingEvolution& operator=(const FormulaLoadingEvolution&) = delete;
    //! \brief deleted move constructor
    FormulaLoadingEvolution(FormulaLoadingEvolution&&) = delete;
    //! \brief deleted move assignment operator
    FormulaLoadingEvolution& operator=(FormulaLoadingEvolution&&) = delete;
    [[nodiscard]] std::optional<real> getValue(
        Context& ctx, const real t) const noexcept override;
    //! \brief destructor
    ~FormulaLoadingEvolution() noexcept override;

   private:
    //! \brief evaluator of the formula, the time being the variable `t`
    mutable tfel::math::Evaluator evaluator;
  };  // end of struct FormulaLoadingEvolution

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_FORMULALOADINGEVOLUTION_HXX */