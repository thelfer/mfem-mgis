/*!
 * \file   include/MFEMMGIS/Loading/LoadingEvolutionFactory.ixx
 * \brief  This file implements the methods of the
 * `StandardLoadingEvolutionGenerator` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_IXX
#define LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_IXX

namespace mfem_mgis {

  template <std::derived_from<AbstractLoadingEvolution> LoadingEvolutionType>
  std::unique_ptr<AbstractLoadingEvolution>
  StandardLoadingEvolutionGenerator<LoadingEvolutionType>::operator()(
      Context& ctx, const Parameters& parameters) noexcept {
    return make_unique<LoadingEvolutionType>(ctx, parameters);
  }  // end of operator()

  template <std::derived_from<AbstractLoadingEvolution> LoadingEvolutionType>
  StandardLoadingEvolutionGenerator<
      LoadingEvolutionType>::~StandardLoadingEvolutionGenerator() noexcept =
      default;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_LOADING_LOADINGEVOLUTIONFACTORY_IXX */