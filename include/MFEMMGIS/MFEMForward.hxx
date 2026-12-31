/*!
 * \file   include/MFEMMGIS/MFEMForward.hxx
 * \brief  This file declares aliases to MFEM classes
 * \author Thomas Helfer
 * \date   11/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_MFEMFORWARD_HXX
#define LIB_MFEM_MGIS_MFEMFORWARD_HXX

#include <type_traits>
#include "mfem/config/config.hpp"
#include "mfem/general/globals.hpp"
#include "mfem/fem/geom.hpp"

namespace mfem {

  class OptionsParser;
  class Vector;
  class GridFunction;
  class DenseMatrix;
  class Mesh;
  class SubMesh;
  class FiniteElementSpace;
  class FiniteElementCollection;
  class FiniteElement;
  class ElementTransformation;
  class IntegrationRule;
  class LinearForm;
  class BilinearForm;
  class NonlinearForm;
  class ParGridFunction;
  class ParMesh;
  class ParSubMesh;
  class ParFiniteElementSpace;
  class ParNonlinearForm;
  class ParLinearForm;
  class ParBilinearForm;
  class LinearFormIntegrator;
  class BilinearFormIntegrator;
  class NonlinearFormIntegrator;
  class Solver;
  class IterativeSolver;
  class IntegrationPoint;
  //
  template <class>
  class Array;
  //
  class SparseMatrix;
  class HypreParMatrix;
  //
#ifdef MFEM_USE_PETSC
  class PetscNonlinearSolver;
#endif /* LIB_MFEM_MGIS_MFEMFORWARD_HXX */

}  // end of namespace mfem

namespace mfem_mgis {

  //! \brief a simple alias to the `MFEM` finite element collection class
  using FiniteElementCollection = mfem::FiniteElementCollection;

  /*!
   * \brief a simple alias used to select the `MFEM` class handling the mesh
   * depending on whether a parallel computation is considered or not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using Mesh = std::conditional_t<parallel, mfem::ParMesh, mfem::Mesh>;
  /*!
   * \brief a simple alias used to select the `MFEM` class handling the sub mesh
   * depending on whether a parallel computation is considered or not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using SubMesh = std::conditional_t<parallel, mfem::ParSubMesh, mfem::SubMesh>;
  /*!
   * \brief a simple alias used to select the `MFEM` class handling the
   * finite element space depending on whether a parallel computation is
   * considered or not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using FiniteElementSpace = std::conditional_t<parallel,
                                                mfem::ParFiniteElementSpace,
                                                mfem::FiniteElementSpace>;
  /*!
   * \brief a simple alias used to select the `MFEM` class representing a
   * linear form depending on whether a parallel computation is considered or
   * not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using LinearForm =
      std::conditional_t<parallel, mfem::ParLinearForm, mfem::LinearForm>;
  /*!
   * \brief a simple alias used to select the `MFEM` class representing a
   * bilinear form depending on whether a parallel computation is considered or
   * not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using BilinearForm =
      std::conditional_t<parallel, mfem::ParBilinearForm, mfem::BilinearForm>;
  /*!
   * \brief a simple alias used to select the `MFEM` class representing a
   * non linear form depending on whether a parallel computation is considered
   * or not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using NonlinearForm =
      std::conditional_t<parallel, mfem::ParNonlinearForm, mfem::NonlinearForm>;
  /*!
   * \brief a simple alias to the `MFEM` class representing a
   * linear form integrator.
   */
  using LinearFormIntegrator = mfem::LinearFormIntegrator;
  /*!
   * \brief a simple alias to the `MFEM` class representing a
   * bilinear form integrator.
   */
  using BilinearFormIntegrator = mfem::BilinearFormIntegrator;
  /*!
   * \brief a simple alias to the `MFEM` class representing a
   * non linear form integrator.
   */
  using NonlinearFormIntegrator = mfem::NonlinearFormIntegrator;
  /*!
   * \brief a simple alias used to select the `MFEM` class representing a
   * grid function depending on whether a parallel computation is considered
   * or not.
   * \tparam parallel: flag stating if a parallel computation is considered.
   */
  template <bool parallel>
  using GridFunction =
      std::conditional_t<parallel, mfem::ParGridFunction, mfem::GridFunction>;
  //! \brief a simple alias to the `MFEM` base class of linear solvers
  using LinearSolver = mfem::Solver;
  //! \brief a simple alias to the `MFEM` base class of iterative solvers
  using IterativeSolver = mfem::IterativeSolver;
  //! \brief a simple alias to the `MFEM` base class of preconditioners
  using LinearSolverPreconditioner = mfem::Solver;
  //!

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_MFEM_FORWARD_HXX */
