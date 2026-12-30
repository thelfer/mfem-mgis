/*!
 * \file   MFEMMGIS/PostProcessing/AbstractCurve.hxx
 * \brief  This file declares the `AbstractCurve` class.
 * \author Thomas Helfer
 * \date   29/09/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_POSTPROCESSING_ABSTRACTCURVE_HXX
#define LIB_MFEMMGIS_POSTPROCESSING_ABSTRACTCURVE_HXX

#include <string>
#include <vector>
#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"

namespace mfem_mgis {

  /*!
   * \brief base struct for curves
   *
   * A curve is defined as an abstraction to compute a set of values
   * for the post-processing of a simulation, such as:
   *
   * - the value of a nodal field at a given point
   * - the integral value of a field on integration points
   * - the mean value of a field on integration points
   * - the value of a uniform evaluator
   * - etc...
   *
   * Most curves imply a reduction across MPI processes.
   */
  struct MFEM_MGIS_EXPORT AbstractCurve {
    //! \return a description of each value returned by the curve
    [[nodiscard]] virtual std::vector<std::string> getDescriptions()
        const noexcept = 0;
    /*!
     * \brief return the values of the curve at the given time
     * \param[in, out] ctx: execution context
     * \param[in] ts: time step stage
     * \return the values of the curve
     *
     * \note all MPI processes are synchronized after this call
     */
    [[nodiscard]] virtual std::optional<std::vector<real>> getValues(
        Context& ctx, const TimeStepStage ts) const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractCurve() noexcept;
  };  // end of AbstractCurve

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_POSTPROCESSING_ABSTRACTCURVE_HXX */
