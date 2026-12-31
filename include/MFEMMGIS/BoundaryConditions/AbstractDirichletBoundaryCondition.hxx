/*!
 * \file
 * include/MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx
 * \brief  This file declares the `AbstractDirichletBoundaryCondition` class
 * \author Thomas Helfer
 * \date   18/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTDIRICHLETBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTDIRICHLETBOUNDARYCONDITION_HXX

#include <memory>
#include <vector>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;
  struct LoadingEvolutionManager;

  /*!
   * \brief abstract class for the definition of Dirichlet boundary conditions.
   */
  struct MFEM_MGIS_EXPORT AbstractDirichletBoundaryCondition {
    /*!
     * \return the list of degrees of freedom treated by this boundary
     * condition
     */
    virtual std::vector<size_type> getHandledDegreesOfFreedom() const = 0;
    /*!
     * \brief update the values of the imposed degrees of freedom
     * \param[in, out] ctx: execution context
     * \param[in, out] u: unknown vector
     * \param[in] t: time at the end of the time step
     * \return true on success
     */
    [[nodiscard]] virtual bool updateImposedValues(
        Context& ctx, mfem::Vector& u, const real t) const noexcept = 0;
    /*!
     * \brief set the increments of the imposed degrees of freedom between
     * the two given times, multiplied by the given factor
     * \param[in, out] ctx: execution context
     * \param[in, out] du: increment of the unknowns
     * \param[in] ti: time at the beginning of the time step
     * \param[in] te: time at the end of the time step
     * \param[in] f: multiplicative factor
     * \return true on success
     */
    [[nodiscard]] virtual bool setImposedValuesIncrements(
        Context& ctx,
        mfem::Vector& du,
        const real ti,
        const real te,
        const real f) const noexcept = 0;
    /*!
     * \brief return the loading evolution manager the boundary condition is
     * bound to
     * \return the manager, empty if the boundary condition is not bound to a
     * problem
     * \note a boundary condition bound to a problem shall not be added to
     * another problem, see
     * `AbstractNonLinearEvolutionProblem::addBoundaryCondition`
     */
    [[nodiscard]] virtual OptionalReference<const LoadingEvolutionManager>
    getLoadingEvolutionManager() const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractDirichletBoundaryCondition() noexcept;
  };  // end of struct AbstractDirichletBoundaryCondition

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTDIRICHLETBOUNDARYCONDITION_HXX \
        */
