/*!
 * \file   src/DirichletBoundaryConditionBase.cxx
 * \brief  This file implements the `DirichletBoundaryConditionBase` class
 * \author Thomas Helfer
 * \date   18/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include "mfem/general/array.hpp"
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/DirichletBoundaryConditionBase.hxx"

namespace mfem_mgis {

  template <bool parallel>
  static std::vector<size_type> buildDegreesOfFreedomList(
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& bids,
      const size_type c) {
    // a negative value selects all the components, as in `MFEM`
    const auto nc = fed.getFiniteElementSpace<parallel>().GetVDim();
    if (c >= nc) {
      raise(
          "DirichletBoundaryConditionBase::DirichletBoundaryConditionBase: "
          "invalid component '" +
          std::to_string(c) + "', the unknowns have " + std::to_string(nc) +
          " component(s)");
    }
    auto& m = fed.getMesh<parallel>();
    auto boundaries_markers =
        mfem::Array<mfem_mgis::size_type>(m.bdr_attributes.Max());
    boundaries_markers = 0;
    for (const auto& bid : bids) {
      boundaries_markers[bid - 1] = 1;
    }
    auto tmp = mfem::Array<mfem_mgis::size_type>{};
    fed.getFiniteElementSpace<parallel>().GetEssentialTrueDofs(
        boundaries_markers, tmp, c);
    return std::vector<size_type>(tmp.GetData(), tmp.GetData() + tmp.Size());
  }  // end of buildDegreesOfFreedomList

  static std::vector<size_type> buildDegreesOfFreedomListDispatch(
      attributes::MayThrow,
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& bids,
      const size_type c) {
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return buildDegreesOfFreedomList<true>(fed, bids, c);
#else
      raise(
          "DirichletBoundaryConditionBase::DirichletBoundaryConditionBase: "
          "unsupported parallel computations");
#endif
    }
    return buildDegreesOfFreedomList<false>(fed, bids, c);
  }  // end of buildDegreesOfFreedomListDispatch

  DirichletBoundaryConditionBase::DirichletBoundaryConditionBase(
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& bid,
      const size_type c)
      : dofs(buildDegreesOfFreedomListDispatch(may_throw, fed, bid, c)) {
  }  // end of DirichletBoundaryConditionBase::DirichletBoundaryConditionBase

  std::vector<size_type>
  DirichletBoundaryConditionBase::getHandledDegreesOfFreedom() const {
    return this->dofs;
  }  // end of getHandledDegreesOfFreedom

  OptionalReference<const LoadingEvolutionManager>
  DirichletBoundaryConditionBase::getLoadingEvolutionManager() const noexcept {
    return nullptr;
  }  // end of getLoadingEvolutionManager

  DirichletBoundaryConditionBase::~DirichletBoundaryConditionBase() = default;

}  // end of namespace mfem_mgis
