/*!
 * \file   MFEMMGIS/AbstractTimeIncrementComputer.hxx
 * \brief  This file declares the `AbstractTimeIncrementComputer` class
 * \date   04/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_ABSTRACTTIMEINCREMENTCOMPUTER_HXX
#define LIB_MFEM_MGIS_ABSTRACTTIMEINCREMENTCOMPUTER_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief class used to determine a new time increment at the
   * beginning of a new time step.
   */
  struct MFEM_MGIS_EXPORT AbstractTimeIncrementComputer {
    /*!
     * \brief method called before the start of a simulation
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] virtual bool initialize(Context& ctx) noexcept = 0;
    /*!
     * \brief this method is called at the end of a time step,
     * before updating the state of the system.
     *
     * This method allows the time step computer to predict
     * the next time increment.
     *
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] virtual bool prepareNextTimeStep(Context& ctx) noexcept = 0;
    /*!
     * \return the next time increment
     * \param[in, out] ctx: execution context
     * \param[in] t: current time in the temporal sequence
     * \param[in] te: end of the temporal sequence
     */
    [[nodiscard]] virtual std::optional<real> getNextTimeIncrement(
        Context& ctx, const real t, const real te) const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractTimeIncrementComputer() noexcept;
  };

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_ABSTRACTTIMEINCREMENTCOMPUTER_HXX */
