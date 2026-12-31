/*!
 * \file   include/MFEMMGIS/Loading/LoadingEvolutionHandle.hxx
 * \brief  This file declares the `LoadingEvolutionHandle` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONHANDLE_HXX
#define LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONHANDLE_HXX

#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  // forward declarations
  struct AbstractNonLinearEvolutionProblem;
  struct LoadingEvolutionManager;
  struct Parameters;

  /*!
   * \brief handle to a loading evolution
   *
   * A handle is either bound to a loading evolution or to the name of a
   * loading evolution registered in the loading evolution manager of a
   * nonlinear evolution problem. In the latter case, the loading evolution
   * is retrieved lazily, the first time it is required, so that it can be
   * declared after the object holding the handle. Handles are used to
   * implement the `LoadingEvolution` parameter of the boundary conditions
   * and, more generally, of any object built from parameters.
   * \see LoadingEvolutionManager
   */
  struct MFEM_MGIS_EXPORT LoadingEvolutionHandle {
    /*!
     * \brief constructor from a loading evolution
     * \param[in] loading: loading evolution
     * \warning an exception is thrown if `loading` is null
     */
    LoadingEvolutionHandle(std::shared_ptr<AbstractLoadingEvolution> loading);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters
     * \param[in] n: name of the parameter holding the loading evolution
     * \warning an exception is thrown if the parameter is missing, if it is
     * neither a string, a number nor a `std::function<real(const real)>`, or
     * if the function is empty
     * \note if the parameter is a string, the handle is bound to the loading
     * evolution registered in the loading evolution manager of `p` under this
     * name and the loading evolution is retrieved lazily. If the parameter is
     * a number, a `ConstantLoadingEvolution` is built. If the parameter is a
     * function, a `FunctionLoadingEvolution` is built. In all cases the
     * handle is bound to the loading evolution manager of `p`, see
     * `getLoadingEvolutionManager`.
     */
    LoadingEvolutionHandle(Context& ctx,
                           const AbstractNonLinearEvolutionProblem& p,
                           const Parameters& params,
                           std::string_view n);
    /*!
     * \brief return the loading evolution
     * \param[in, out] ctx: execution context
     * \return the loading evolution, empty on failure
     * \note the loading evolution is retrieved from the problem the first
     * time this method is called if the handle is bound to a name. The error
     * messages are registered in the context.
     */
    [[nodiscard]] std::optional<std::shared_ptr<AbstractLoadingEvolution>> get(
        Context& ctx) const noexcept;
    /*!
     * \brief return the loading evolution manager the handle is bound to
     * \return the manager, empty if the handle is bound to a loading evolution
     * directly
     */
    [[nodiscard]] OptionalReference<const LoadingEvolutionManager>
    getLoadingEvolutionManager() const noexcept;
    //! \brief destructor
    ~LoadingEvolutionHandle();

   private:
    //! \brief loading evolution, retrieved lazily if the handle is bound to a
    //! name
    mutable std::shared_ptr<AbstractLoadingEvolution> evolution;
    //! \brief loading evolution manager the handle is bound to, null if the
    //! handle is bound to a loading evolution directly
    const LoadingEvolutionManager* manager = nullptr;
    //! \brief name of the loading evolution registered in `manager`
    std::string name;
  };  // end of struct LoadingEvolutionHandle

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONHANDLE_HXX */