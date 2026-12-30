/*!
 * \file   include/MFEMMGIS/Loading/LoadingEvolutionFactory.hxx
 * \brief  This file declares the `LoadingEvolutionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_HXX
#define LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_HXX

#include <map>
#include <memory>
#include <concepts>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameter;
  struct Parameters;

  //! \brief interface class for generators of loading evolutions
  struct AbstractLoadingEvolutionGenerator {
    /*!
     * \brief generate a loading evolution
     * \param[in, out] ctx: execution context
     * \param[in] parameters: parameters used to initialize the loading
     * evolution
     * \return the loading evolution
     */
    [[nodiscard]] virtual std::unique_ptr<AbstractLoadingEvolution> operator()(
        Context& ctx, const Parameters& parameters) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractLoadingEvolutionGenerator() noexcept;
  };  // end of struct AbstractLoadingEvolutionGenerator

  //! \brief generator suitable for most loading evolutions
  template <std::derived_from<AbstractLoadingEvolution> LoadingEvolutionType>
  struct StandardLoadingEvolutionGenerator : AbstractLoadingEvolutionGenerator {
    /*!
     * \brief generate a loading evolution of type `LoadingEvolutionType`
     * \param[in, out] ctx: execution context
     * \param[in] parameters: parameters used to initialize the loading
     * evolution
     * \return the loading evolution
     */
    [[nodiscard]] std::unique_ptr<AbstractLoadingEvolution> operator()(
        Context& ctx, const Parameters& parameters) noexcept override;
    //! \brief destructor
    ~StandardLoadingEvolutionGenerator() noexcept override;
  };  // end of struct StandardLoadingEvolutionGenerator

  //! \brief abstract factory for loading evolutions
  struct MFEM_MGIS_EXPORT LoadingEvolutionFactory {
    //! \return the unique instance of the class
    [[nodiscard]] static LoadingEvolutionFactory& get() noexcept;
    //
    //! \brief deleted move constructor
    LoadingEvolutionFactory(LoadingEvolutionFactory&&) = delete;
    //! \brief deleted copy constructor
    LoadingEvolutionFactory(const LoadingEvolutionFactory&) = delete;
    //! \brief deleted move assignment
    LoadingEvolutionFactory& operator=(LoadingEvolutionFactory&&) = delete;
    //! \brief deleted copy assignment
    LoadingEvolutionFactory& operator=(const LoadingEvolutionFactory&) = delete;
    /*!
     * \brief register a new loading evolution
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the loading evolution
     * \param[in] g: generator of the loading evolution
     * \return true on success
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        std::unique_ptr<AbstractLoadingEvolutionGenerator> g) noexcept;
    /*!
     * \brief check whether a loading evolution is declared
     * \param[in] n: name of the loading evolution
     * \return true if a loading evolution is declared with this name
     */
    [[nodiscard]] bool contains(std::string_view n) const noexcept;
    /*!
     * \brief generate a loading evolution
     * \return the requested loading evolution
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the loading evolution
     * \param[in] parameters: parameters passed to the loading evolution
     */
    [[nodiscard]] std::unique_ptr<AbstractLoadingEvolution> generate(
        Context& ctx,
        std::string_view n,
        const Parameters& parameters) const noexcept;

   private:
    //! \brief default constructor
    LoadingEvolutionFactory() noexcept;
    //! \brief destructor
    ~LoadingEvolutionFactory();
    //! \brief registered generators
    std::map<std::string,
             std::unique_ptr<AbstractLoadingEvolutionGenerator>,
             std::less<>>
        generators;
  };  // end of struct LoadingEvolutionFactory

  /*!
   * \brief builds a loading evolution from its specification
   * \param[in, out] ctx: execution context
   * \param[in] spec: specification of the loading evolution. It is either a
   * raw number, which is converted to a `ConstantLoadingEvolution`, or a
   * dictionary with a unique entry, associating the type of the loading
   * evolution, as declared in the `LoadingEvolutionFactory`, to its
   * parameters
   * \return the loading evolution, null on failure
   * \note the `FormulaLoadingEvolution` accepts a single string: the
   * specification {"Formula": "t"} is a shorthand for {"Formula":
   * {"Formula": "t"}}. The `ConstantLoadingEvolution` is built from a raw
   * number and from the specification {"Constant": value}, where "value"
   * is a number
   * \see LoadingEvolutionFactory
   */
  MFEM_MGIS_EXPORT [[nodiscard]]
      std::shared_ptr<AbstractLoadingEvolution> makeLoadingEvolution(
          Context& ctx, const Parameter& spec) noexcept;

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Loading/LoadingEvolutionFactory.ixx"

#endif /* LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_HXX */