/*!
 * \file   include/MFEMMGIS/Loading/FunctionLoadingEvolution.hxx
 * \brief  This file declares the `FunctionLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_FUNCTIONLOADINGEVOLUTION_HXX
#define LIB_MFEM_MGIS_LOADING_FUNCTIONLOADINGEVOLUTION_HXX

#include <functional>
#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  /*!
   * \brief loading evolution derived from a function
   *
   * The value of the loading is provided by a `std::function` returning the
   * value of the loading as a function of time. This implementation is
   * basically used to build loading evolutions from functions passed as
   * parameters, e.g. by the boundary conditions supporting loading
   * evolutions.
   * \see LoadingEvolutionFactory
   */
  struct MFEM_MGIS_EXPORT FunctionLoadingEvolution : AbstractLoadingEvolution {
    /*!
     * \brief constructor
     * \param[in] function: function returning the value of the loading as a
     * function of time
     * \warning an exception is thrown if the function is empty
     */
    FunctionLoadingEvolution(std::function<real(const real)> function);
    //! \brief deleted copy constructor
    FunctionLoadingEvolution(const FunctionLoadingEvolution&) = delete;
    //! \brief deleted copy assignment operator
    FunctionLoadingEvolution& operator=(const FunctionLoadingEvolution&) =
        delete;
    //! \brief move constructor
    FunctionLoadingEvolution(FunctionLoadingEvolution&&) = default;
    //! \brief move assignment operator
    FunctionLoadingEvolution& operator=(FunctionLoadingEvolution&&) = default;
    [[nodiscard]] std::optional<real> getValue(
        Context& ctx, const real t) const noexcept override;
    //! \brief destructor
    ~FunctionLoadingEvolution() noexcept override;

   private:
    //! \brief function returning the value of the loading
    std::function<real(const real)> function;
  };  // end of struct FunctionLoadingEvolution

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_FUNCTIONLOADINGEVOLUTION_HXX */