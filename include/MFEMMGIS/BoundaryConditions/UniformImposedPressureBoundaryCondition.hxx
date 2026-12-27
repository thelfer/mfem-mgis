/*!
 * \file
 * include/MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx
 * \brief  This file declares the `UniformImposedPressureBoundaryCondition`
 * class
 * \author Thomas Helfer
 * \date   8/06/2020
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/densemat.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionHandle.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  struct FiniteElementDiscretization;
  struct AbstractNonLinearEvolutionProblem;

  /*!
   * \brief a uniform pressure imposed on a set of boundaries. Its value
   * evolves in time.
   */
  struct MFEM_MGIS_EXPORT UniformImposedPressureBoundaryCondition final
      : public AbstractBoundaryCondition {
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters defining the boundary condition:
     * `Boundary` or `Boundaries` and `LoadingEvolution`, which is either a
     * string naming a loading evolution registered in `p` or a function
     * returning the imposed pressure (required)
     * \warning an exception is thrown if `LoadingEvolution` is missing or
     * invalid
     */
    UniformImposedPressureBoundaryCondition(
        AbstractNonLinearEvolutionProblem& p, const Parameters& params);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] prvalues: function returning the imposed values
     * \warning an exception is thrown if `prvalues` is empty
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type bid,
        std::function<real(const real)> prvalues);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed pressure
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type bid,
        std::shared_ptr<AbstractLoadingEvolution> loading);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] prvalues: function returning the imposed values
     * \warning an exception is thrown if `prvalues` is empty
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view bid,
        std::function<real(const real)> prvalues);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed pressure
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view bid,
        std::shared_ptr<AbstractLoadingEvolution> loading);
#ifdef MFEM_USE_MPI
    /*!
     * \brief add the nonlinear form integrator describing the imposed
     * pressure
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] f: form
     * \param[in] u: current estimate of the solution at the end of the time
     * step
     * \return true on success
     */
    [[nodiscard]] bool addNonlinearFormIntegrator(
        Context& ctx,
        NonlinearForm<true>& f,
        const mfem::Vector& u) noexcept override;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief add the nonlinear form integrator describing the imposed
     * pressure
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] f: form
     * \param[in] u: current estimate of the solution at the end of the time
     * step
     * \return true on success
     */
    [[nodiscard]] bool addNonlinearFormIntegrator(
        Context& ctx,
        NonlinearForm<false>& f,
        const mfem::Vector& u) noexcept override;
#ifdef MFEM_USE_MPI
    /*!
     * \brief add the linear form integrator describing the imposed pressure
     * at the end of the time step
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] a: form computing the jacobian matrix
     * \param[in, out] b: form computing the right hand side
     * \param[in] u: solution at the beginning of the time step
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] bool addLinearFormIntegrators(
        Context& ctx,
        BilinearForm<true>& a,
        LinearForm<true>& b,
        const mfem::Vector& u,
        const real t,
        const real dt) noexcept override;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief add the linear form integrator describing the imposed pressure
     * at the end of the time step
     *
     * \param[in, out] ctx: execution context
     * \param[in, out] a: form computing the jacobian matrix
     * \param[in, out] b: form computing the right hand side
     * \param[in] u: solution at the beginning of the time step
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] bool addLinearFormIntegrators(
        Context& ctx,
        BilinearForm<false>& a,
        LinearForm<false>& b,
        const mfem::Vector& u,
        const real t,
        const real dt) noexcept override;
    /*!
     * \brief set the pressure to its value at the end of the time step
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] bool setup(Context& ctx,
                             const real t,
                             const real dt) noexcept override;
    /*!
     * \brief return the loading evolution manager the boundary condition is
     * bound to
     * \return the manager, empty if the boundary condition has been built
     * without a problem
     */
    [[nodiscard]] OptionalReference<const LoadingEvolutionManager>
    getLoadingEvolutionManager() const noexcept override;
    //! \brief copy constructor (disabled)
    UniformImposedPressureBoundaryCondition(
        const UniformImposedPressureBoundaryCondition&) = delete;
    //! \brief move constructor (disabled)
    UniformImposedPressureBoundaryCondition(
        UniformImposedPressureBoundaryCondition&&) = delete;
    //! \brief standard assignment (disabled)
    UniformImposedPressureBoundaryCondition& operator=(
        const UniformImposedPressureBoundaryCondition&) = delete;
    //! \brief move assignment (disabled)
    UniformImposedPressureBoundaryCondition& operator=(
        UniformImposedPressureBoundaryCondition&&) = delete;
    //! \brief destructor
    ~UniformImposedPressureBoundaryCondition() override;

   protected:
    //! \brief internal structure
    struct UniformImposedPressureFormIntegratorBase;
    //! \brief linear form integrator imposing the pressure
    struct UniformImposedPressureLinearFormIntegrator;
    //! \brief nonlinear form integrator imposing the pressure
    struct UniformImposedPressureNonlinearFormIntegrator;
    //! \brief finite element discretization
    const FiniteElementDiscretization finiteElementDiscretization;
    //! \brief list of boundary identifiers
    std::vector<size_type> bids;
    //! \brief markers of the boundaries
    mfem::Array<mfem_mgis::size_type> boundaries_markers;
    //! \brief handle to the loading evolution describing the evolution of the
    //! imposed pressure
    LoadingEvolutionHandle loading_evolution;
    //! \brief underlying integrator
    UniformImposedPressureNonlinearFormIntegrator* const nfi = nullptr;
    //! \brief if the integrator must be freed by the destructor
    bool shallFreeIntegrator = true;
  };  // end of UniformImposedPressureBoundaryCondition

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX \
        */
