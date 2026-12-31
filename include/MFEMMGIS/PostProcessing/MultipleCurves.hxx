/*!
 * \file   MFEMMGIS/PostProcessing/MultipleCurves.hxx
 * \brief  This file declares the `MultipleCurves` class
 * \author Thomas Helfer
 * \date   07/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PostProcessing/AbstractCurve.hxx"

#ifndef LIB_MFEM_MGIS_POSTPROCESSING_MULTIPLECURVES_HXX
#define LIB_MFEM_MGIS_POSTPROCESSING_MULTIPLECURVES_HXX

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  struct PhysicalSystem;

  //! \brief class gathering the results of various curves
  struct MFEM_MGIS_EXPORT MultipleCurves : AbstractCurve {
    //! \brief default constructor
    MultipleCurves();
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] ps: physical system
     * \param[in] parameters: parameters
     */
    MultipleCurves(Context &ctx,
                   PhysicalSystem &ps,
                   const Parameters &parameters);
    /*!
     * \brief add a new curve
     * \param[in, out] ctx: execution context
     * \param[in] c: curve
     * \return true on success
     */
    [[nodiscard]] bool addCurve(Context &ctx,
                                std::shared_ptr<const AbstractCurve> c);
    //
    [[nodiscard]] std::vector<std::string> getDescriptions()
        const noexcept override;
    [[nodiscard]] std::optional<std::vector<real>> getValues(
        Context &ctx, const TimeStepStage ts) const noexcept override;
    //! \brief destructor
    ~MultipleCurves() noexcept override;
    //! \brief deleted copy constructor
    MultipleCurves(const MultipleCurves&) = delete;
    //! \brief deleted copy assignment
    MultipleCurves& operator=(const MultipleCurves&) = delete;
    //! \brief deleted move constructor
    MultipleCurves(MultipleCurves&&) = delete;
    //! \brief deleted move assignment
    MultipleCurves& operator=(MultipleCurves&&) = delete;

   private:
    //! \brief underlying curves
    std::vector<std::shared_ptr<const AbstractCurve>> curves;
  };  // end of MultipleCurves

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_POSTPROCESSING_MULTIPLECURVES_HXX */
