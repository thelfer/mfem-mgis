/*!
 * \file   MFEMMGIS/PostProcessing/CurvesPostProcessing.hxx
 * \brief  This file declares the `CurvesPostProcessing` class
 * \author Thomas Helfer
 * \date   29/09/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_POSTPROCESSING_CURVESPOSTPROCESSING_HXX
#define LIB_MFEM_MGIS_POSTPROCESSING_CURVESPOSTPROCESSING_HXX

#include <fstream>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PostProcessing/CurvesWriter.hxx"
#include "MFEMMGIS/PostProcessing/PostProcessingBase.hxx"

namespace mfem_mgis {

  // forward declaration
  struct Parameters;
  struct AbstractCurve;

  /*!
   * \brief post-processing meant to export values extracted using
   * instances of the `AbstractCurve` struct to a file.
   */
  struct MFEM_MGIS_EXPORT CurvesPostProcessing : public PostProcessingBase {
    //! \return a description of each parameter of this struct
    static std::map<std::string, std::string>
    getParametersDescription() noexcept;
    //! \return a description of the post-processing
    static std::string getDescription() noexcept;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] ps: physical system
     * \param[in] params: parameters
     */
    CurvesPostProcessing(Context& ctx,
                         PhysicalSystem& ps,
                         const Parameters& params);
    //
    [[nodiscard]] std::string getName() const noexcept override;
    [[nodiscard]] bool executeInitialPostProcessingTasks(
        Context& ctx, const real t) noexcept override;
    [[nodiscard]] bool executePostProcessingTasks(
        Context& ctx,
        const TimeStep& ts,
        const bool isPostProcessingRequired) noexcept override;
    /*!
     * \brief add a new curve
     * \param[in, out] ctx: execution context
     * \param[in] c: curve
     * \return true on success
     */
    [[nodiscard]] bool add(Context& ctx,
                           std::shared_ptr<AbstractCurve> c) noexcept;
    //     /*
    //      * \brief add a new curve
    //      * \param[in, out] ctx: execution context
    //      * \param[in] n: name of the curve
    //      * \param[in] params: parameters
    //      * \return true on success
    //      */
    //     [[nodiscard]] bool add(Context &,
    //                            std::string_view,
    //                            const Parameters &) noexcept;
    //! \brief destructor
    ~CurvesPostProcessing() noexcept override;

   private:
    //! \brief curve writer
    CurvesWriter writer;
    /*!
     * \brief boolean stating if values shall be exported at the beginning of
     * the first time step
     */
    const bool executeInitialPostProcessing;
  };

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_POSTPROCESSING_CURVESPOSTPROCESSING_HXX */
