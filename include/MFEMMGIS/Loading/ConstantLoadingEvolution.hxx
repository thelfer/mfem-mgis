/*!
 * \file   include/MFEMMGIS/Loading/ConstantLoadingEvolution.hxx
 * \brief  This file declares the `ConstantLoadingEvolution` class
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_CONSTANTLOADINGEVOLUTION_HXX
#define LIB_MFEM_MGIS_LOADING_CONSTANTLOADINGEVOLUTION_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  /*!
   * \brief loading evolution whose value does not depend on time
   *
   * A constant loading evolution provides a constant value. It is built
   * automatically when a loading evolution is specified by a raw number, or
   * by the specification {"Constant": value}, where "value" is a number.
   * \see AbstractLoadingEvolution
   * \see makeLoadingEvolution
   */
  struct MFEM_MGIS_EXPORT ConstantLoadingEvolution : AbstractLoadingEvolution {
    /*!
     * \brief constructor
     * \param[in] loading_value: value of the loading
     */
    ConstantLoadingEvolution(const real loading_value);
    /*!
     * \brief copy constructor
     */
    ConstantLoadingEvolution(const ConstantLoadingEvolution&) = default;
    /*!
     * \brief copy assignment operator
     */
    ConstantLoadingEvolution& operator=(const ConstantLoadingEvolution&) =
        default;
    /*!
     * \brief move constructor
     */
    ConstantLoadingEvolution(ConstantLoadingEvolution&&) noexcept = default;
    /*!
     * \brief move assignment operator
     */
    ConstantLoadingEvolution& operator=(ConstantLoadingEvolution&&) noexcept =
        default;
    /*!
     * \brief get the value of the loading
     * \param[in, out] ctx: execution context
     * \param[in] t: time
     * \return the value of the loading, which does not depend on time
     */
    [[nodiscard]] std::optional<real> getValue(
        Context& ctx, const real t) const noexcept override;
    //! \brief destructor
    ~ConstantLoadingEvolution() noexcept override;

   private:
    //! \brief value of the loading
    real value;
  };  // end of struct ConstantLoadingEvolution

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_CONSTANTLOADINGEVOLUTION_HXX */
