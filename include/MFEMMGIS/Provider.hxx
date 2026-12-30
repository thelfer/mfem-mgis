/*!
 * \file   MFEMMGIS/Provider.hxx
 * \brief  This file declares the `Provider` class
 * \date   12/12/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PROVIDER_HXX
#define LIB_MFEM_MGIS_PROVIDER_HXX

#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ExitStatus.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"

namespace mfem_mgis {

  // forward declarations
  struct QPDependency;
  struct QPEvaluatorsFactory;
  struct DependenciesManager;

  //! \brief this class describes an object able to resolve a dependency
  struct MFEM_MGIS_EXPORT Provider {
    /*!
     * \return the name of the provider
     *
     * \note as most providers are also coupling items which have a `getName`
     * method, we named this method `getIdentifier` rather than `getName` to
     * avoid conflicts.
     */
    [[nodiscard]] virtual std::string getIdentifier() const noexcept = 0;
    /*!
     * \brief analyse the given dependency. If a provider can resolve this
     * dependency, it shall declare itself as the provider of the dependency.
     * It can then declare additional dependencies.
     *
     * \note since the given dependency may not have concrete  specifications,
     * they must not be checked in this method. The implementation may check
     * that the specifications of the dependencies are compatible with what
     * the provider may provide using the
     * `DependencyBase::matchesSpecifications` method, but this is automatically
     * done by the  `DependenciesManager::setProvider` method .
     *
     * \note The `reportInvalidResolveDependencyCall` can be called to
     * report an error
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] dm: dependencies manager
     * \param[in] d: dependency
     * \param[in] ts: time step stage
     * \return true on success
     */
    [[nodiscard]] virtual bool analyseDependency(
        Context& ctx,
        DependenciesManager& dm,
        const QPDependency& d,
        const TimeStepStage ts) const noexcept = 0;
    /*!
     * \brief resolve the dependency
     *
     * \note since the given dependency must have been resolved by this
     * provider, checking the specifications of the dependencies shall not
     * be required. The implementations of `resolveDependency` are free to
     * call `DependencyBase::checkSpecifications` for a somehow paranoid check.
     *
     * \note The `reportInvalidResolveDependencyCall` can be called to
     * report an error
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] f: evaluator factory
     * \param[in] d: dependency
     * \param[in] ts: time step stage
     * \return true on success
     */
    [[nodiscard]] virtual bool resolveDependency(
        Context& ctx,
        QPEvaluatorsFactory& f,
        const QPDependency& d,
        const TimeStepStage ts) const noexcept = 0;
    //! \brief destructor
    virtual ~Provider() noexcept;

   protected:
    /*!
     * \brief method that can be called to report an invalid call to the
     * resolveDependency method
     * \param[in, out] ctx: execution context
     * \param[in] d: dependency
     * \return false
     */
    [[nodiscard]] static bool reportInvalidResolveDependencyCall(
        Context& ctx, const QPDependency& d) noexcept;
  };  // end of Provider

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_PROVIDER_HXX */
