/*!
 * \file   MFEMMGIS/UnknownsFunction.hxx
 * \brief  this file declares the `UnknownsFunction` structure used to expose the
 * unknowns of a non linear evolution problem to python
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_UNKNOWNSFUNCTION_HXX
#define LIB_MFEM_MGIS_UNKNOWNSFUNCTION_HXX

#include "mfem/linalg/ordering.hpp"
#include "mfem/linalg/vector.hpp"

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"

namespace mfem_mgis::python {

  /*!
   * \brief a view of the unknowns of a non linear evolution problem
   *
   * Instances of this structure are returned by the `getUnknowns` method of
   * `NonLinearEvolutionProblem`: they wrap the `mfem::Vector` holding the
   * unknowns, which is not exposed to python. The vector is owned by the
   * problem: this structure holds a non-owning pointer to it. The problem is
   * kept alive by `py::keep_alive` applied to `getUnknowns`.
   *
   * The structure also holds the finite element discretization the unknowns
   * are defined on: it is used by the `reduce` function to map the values of
   * the unknowns onto a dof function.
   */
  struct UnknownsFunction {
    //! pointer to the unknowns, which are owned by the problem
    mfem::Vector* unknowns;
    //! number of components of the unknowns
    mfem_mgis::size_type n_components;
    //! ordering of the degrees of freedom of the underlying finite element
    //! space
    mfem::Ordering::Type ordering;
    //! finite element discretization the unknowns are defined on
    FiniteElementDiscretization finite_element_discretization;
  };

  /*!
   * \brief returns the ordering of the degrees of freedom of the finite
   * element space underlying the given finite element discretization
   * \param[in] fed: finite element discretization
   */
  [[nodiscard]] inline mfem::Ordering::Type getFiniteElementSpaceOrdering(
      const FiniteElementDiscretization& fed) {
    if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return fed.getFiniteElementSpace<true>().GetOrdering();
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return fed.getFiniteElementSpace<false>().GetOrdering();
  }  // end of getFiniteElementSpaceOrdering

}  // end of namespace mfem_mgis::python

#endif /* LIB_MFEM_MGIS_UNKNOWNSFUNCTION_HXX */