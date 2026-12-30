/*!
 * \file   include/MFEMMGIS/Loading/DataLoadingEvolution.hxx
 * \brief  This file declares the `DataLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_DATALOADINGEVOLUTION_HXX
#define LIB_MFEM_MGIS_LOADING_DATALOADINGEVOLUTION_HXX

#include <optional>
#include <vector>
#include "TFEL/Math/CubicSpline.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  /*!
   * \brief loading evolution derived from a set of time/value pairs
   *
   * The values of the loading are provided at a discrete set of times,
   * given either by the `Values` parameter, which is a dictionary
   * associating a time, written as a string, to the value of the loading
   * at this time, or by the `Times` and `Values` parameters, which are
   * lists of times and of values associated with these times. Between
   * two consecutive times, the value of the loading is either
   * interpolated linearly or by a cubic spline, depending on the
   * `Interpolation` parameter. Outside the range of the provided times, the
   * value of the loading is either kept constant, i.e. equal to the value
   * given by the first or the last time/value pair, or extrapolated linearly,
   * depending on the `Extrapolation` parameter.
   * \see LoadingEvolutionFactory
   */
  struct MFEM_MGIS_EXPORT DataLoadingEvolution : AbstractLoadingEvolution {
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters. The following parameters are accepted:
     * - `Values`: dictionary associating the time, written as a string, with
     * the value of the loading at this time, or list of values associated
     * with the times given by the `Times` parameter (required)
     * - `Times`: times at which the value of the loading is given. When this
     * parameter is set, `Values` shall be a list of values associated with
     * these times
     * - `Interpolation`: interpolation scheme used between two consecutive
     * times. Allowed values are `Linear` and `CubicSpline`. The default value
     * is `Linear`
     * - `Extrapolation`: extrapolation scheme used outside the range of the
     * provided times. Allowed values are `Bounded`, `Constant`, which are
     * equivalent, and `Linear`. The default value is `Bounded`
     * \warning an exception is thrown if the parameters are invalid
     * \see LoadingEvolutionFactory
     */
    DataLoadingEvolution(Context& ctx, const Parameters& params);
    //! \brief deleted copy constructor
    DataLoadingEvolution(const DataLoadingEvolution&) = delete;
    //! \brief deleted copy assignment operator
    DataLoadingEvolution& operator=(const DataLoadingEvolution&) = delete;
    //! \brief move constructor
    DataLoadingEvolution(DataLoadingEvolution&&) = default;
    //! \brief move assignment operator
    DataLoadingEvolution& operator=(DataLoadingEvolution&&) = default;
    [[nodiscard]] std::optional<real> getValue(
        Context& ctx, const real t) const noexcept override;
    //! \brief destructor
    ~DataLoadingEvolution() noexcept override;

   private:
    //! \brief times at which the values of the loading are provided
    std::vector<real> times;
    //! \brief values of the loading at the times listed in `times`
    std::vector<real> values;
    //! \brief boolean stating if a cubic spline is used for the interpolation
    bool use_cubic_spline;
    //! \brief boolean stating if the loading is extrapolated linearly
    bool linear_extrapolation;
    //! \brief cubic spline interpolating the given data, initialized if and
    //! only if `use_cubic_spline` is true
    std::optional<tfel::math::CubicSpline<real>> cubic_spline;
  };  // end of struct DataLoadingEvolution

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_DATALOADINGEVOLUTION_HXX */