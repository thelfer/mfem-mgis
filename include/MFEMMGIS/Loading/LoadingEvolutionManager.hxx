/*!
 * \file   include/MFEMMGIS/Loading/LoadingEvolutionManager.hxx
 * \brief  This file declares the `LoadingEvolutionManager` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONMANAGER_HXX
#define LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONMANAGER_HXX

#include <map>
#include <memory>
#include <string>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  // forward declaration
  struct Parameter;

  /*!
   * \brief a manager handling a set of loading evolutions, sorted by names
   *
   * The loading evolutions are registered with the `add` method, either
   * from parameters, in which case they are built with the
   * `LoadingEvolutionFactory`, or directly from a shared pointer. The
   * registered loading evolutions are kept alive by the manager and are
   * accessible with the `get` method.
   * \see LoadingEvolutionFactory
   */
  struct MFEM_MGIS_EXPORT LoadingEvolutionManager {
    //! \brief default constructor
    LoadingEvolutionManager() noexcept;
    /*!
     * \brief register a loading evolution built with the
     * `LoadingEvolutionFactory`
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the loading evolution
     * \param[in] params: specification of the loading evolution: a raw
     * number, which is converted to a `ConstantLoadingEvolution`, or a
     * dictionary with a unique entry, associating the type of the loading
     * evolution, as declared in the `LoadingEvolutionFactory`, to its
     * parameters
     * \return true on success
     * \see makeLoadingEvolution
     */
    [[nodiscard]] bool add(Context& ctx,
                           std::string_view n,
                           const Parameter& params) noexcept;
    /*!
     * \brief register a loading evolution
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the loading evolution
     * \param[in] loading: loading evolution
     * \return true on success
     * \note the loading evolution is kept alive by the manager
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        const std::shared_ptr<AbstractLoadingEvolution>& loading) noexcept;
    /*!
     * \brief check whether a loading evolution with the given name is
     * registered
     * \param[in] n: name of the loading evolution
     * \return true if a loading evolution with this name is registered
     */
    [[nodiscard]] bool contains(std::string_view n) const noexcept;
    /*!
     * \brief get a registered loading evolution
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the loading evolution
     * \return a shared pointer to the registered loading evolution, null on
     * failure
     */
    [[nodiscard]] std::shared_ptr<AbstractLoadingEvolution> get(
        Context& ctx, std::string_view n) const noexcept;
    //! \brief destructor
    ~LoadingEvolutionManager();

   private:
    /*!
     * \brief a simple alias
     */
    using EvolutionsContainer =
        std::map<std::string,
                 std::shared_ptr<AbstractLoadingEvolution>,
                 std::less<>>;
    //! \brief registered loading evolutions, sorted by names
    EvolutionsContainer evolutions;
  };  // end of struct LoadingEvolutionManager

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONMANAGER_HXX */