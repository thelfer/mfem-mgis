/*!
 * \file   include/MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx
 * \brief  This file declares the `AbstractBoundaryCondition` class
 * \author Thomas Helfer
 * \date   27/09/2024
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTBOUNDARYCONDITION_HXX

#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct LoadingEvolutionManager;

  /*!
   * \brief base class for non essential boundary conditions
   */
  struct MFEM_MGIS_EXPORT AbstractBoundaryCondition {
#ifdef MFEM_USE_MPI
    /*!
     * \brief add the nonlinear form integrator describing the boundary
     * condition
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] f: form
     * \param[in] u: current estimate of the solution at the end of the time
     * step
     * \return true on success
     */
    [[nodiscard]] virtual bool addNonlinearFormIntegrator(
        Context& ctx,
        NonlinearForm<true>& f,
        const mfem::Vector& u) noexcept = 0;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief add the nonlinear form integrator describing the boundary
     * condition
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] f: form
     * \param[in] u: current estimate of the solution at the end of the time
     * step
     * \return true on success
     */
    [[nodiscard]] virtual bool addNonlinearFormIntegrator(
        Context& ctx,
        NonlinearForm<false>& f,
        const mfem::Vector& u) noexcept = 0;
#ifdef MFEM_USE_MPI
    /*!
     * \brief add the bilinear and linear form integrators
     * describing the boundary condition
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] a: form computing the jacobian matrix
     * \param[in, out] b: form computing the right hand side
     * \param[in] u: solution at the beginning of the time step
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] virtual bool addLinearFormIntegrators(
        Context& ctx,
        BilinearForm<true>& a,
        LinearForm<true>& b,
        const mfem::Vector& u,
        const real t,
        const real dt) noexcept = 0;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief add the bilinear and linear form integrators
     * describing the boundary condition
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] a: form computing the jacobian matrix
     * \param[in, out] b: form computing the right hand side
     * \param[in] u: solution at the beginning of the time step
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] virtual bool addLinearFormIntegrators(
        Context& ctx,
        BilinearForm<false>& a,
        LinearForm<false>& b,
        const mfem::Vector& u,
        const real t,
        const real dt) noexcept = 0;
    /*!
     * \brief method called at the beginning of each resolution
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] virtual bool setup(Context& ctx,
                                     const real t,
                                     const real dt) noexcept = 0;
    /*!
     * \brief return the loading evolution manager the boundary condition is
     * bound to
     * \return the manager, null if the boundary condition is not bound to a
     * problem
     * \note a boundary condition bound to a problem shall not be added to
     * another problem, see
     * `AbstractNonLinearEvolutionProblem::addBoundaryCondition`. The default
     * implementation returns null
     */
    [[nodiscard]] virtual const LoadingEvolutionManager*
    getLoadingEvolutionManager() const noexcept;
    //! \brief destructor
    virtual ~AbstractBoundaryCondition();
  };

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_ABSTRACTBOUNDARYCONDITION_HXX */
