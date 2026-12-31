/*!
 * \file   MFEMMGIS/StationaryResultConvergenceCriterion.hxx
 * \brief  This file declares the
 * `StationaryResultConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_STATIONARY_RESULT_CONVERGENCE_CRITERION_HXX
#define LIB_MFEMMGIS_STATIONARY_RESULT_CONVERGENCE_CRITERION_HXX

#include <map>
#include <string>
#include <unordered_map>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractCouplingSchemeConvergenceCriterion.hxx"

namespace mfem_mgis {

  /*!
   * \brief a convergence criterion which checks that the results provided by
   * the coupling items are stationary, i.e. that the maximum absolute
   * difference between the values provided at two consecutive iterations of
   * the coupling scheme is smaller than a given tolerance.
   *
   * The compared values are read in the output of the coupling items: the
   * output of an item that provides a field shall contain a key holding a
   * list of real values, e.g. `Field`. The items to be compared and the key
   * can be selected with the `Item` and `Key` parameters. The first
   * iteration of a time step initializes the comparison: the criterion is
   * satisfied as soon as two consecutive iterations provide the same values.
   */
  struct MFEM_MGIS_EXPORT StationaryResultConvergenceCriterion
      : AbstractCouplingSchemeConvergenceCriterion {
    //! \brief name of the `Tolerance` parameter
    static const char *const ToleranceParameter;
    //! \brief name of the `Item` parameter
    static const char *const ItemParameter;
    //! \brief name of the `Key` parameter
    static const char *const KeyParameter;
    //! \return a description of this criterion
    [[nodiscard]] static std::string getDescription() noexcept;
    //! \return a description of the parameters of this criterion
    [[nodiscard]] static std::map<std::string, std::string>
    getParametersDescription() noexcept;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] parameters: parameters
     * \throws std::runtime_error if the parameters are invalid
     */
    StationaryResultConvergenceCriterion(Context &ctx,
                                         const Parameters &parameters);
    /*!
     * \brief erase the values stored at the previous iteration: the first
     * iteration of a time step initializes the comparison
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return true on success
     */
    [[nodiscard]] bool performInitializationTasksAtTheBeginningOfTheTimeStep(
        Context &ctx, const TimeStep &ts) noexcept override;
    /*!
     * \brief check that the values provided by the selected coupling items
     * are stationary
     * \return if the criterion is satisfied, empty on failure
     * \param[in, out] ctx: execution context
     * \param[in] o: output of all items of the coupling scheme
     */
    [[nodiscard]] std::optional<bool> check(
        Context &ctx, const ComputeNextStateOutput &o) const noexcept override;
    /*!
     * \brief update the state of the criterion: does nothing
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] bool update(Context &ctx) noexcept override;
    /*!
     * \brief revert the state of the criterion: erases the stored values, so
     * that the first iteration of the restarted time step initializes the
     * comparison
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] bool revert(Context &ctx) noexcept override;
    //! \brief destructor
    ~StationaryResultConvergenceCriterion() noexcept override;

   private:
    //! \brief maximum absolute difference that is accepted
    real tolerance;
    //! \brief name of the selected coupling item, if any
    std::optional<std::string> item_name;
    //! \brief key holding the compared values in the output of the items
    std::string key;
    /*!
     * \brief values provided at the previous iteration, one vector per item.
     * The key is the index of the item in the coupling scheme
     */
    mutable std::unordered_map<size_type, std::vector<real>> previous_values;
  };  // end of struct StationaryResultConvergenceCriterion

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_STATIONARY_RESULT_CONVERGENCE_CRITERION_HXX */