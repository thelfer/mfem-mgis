/*!
 * \file
 * include/MFEMMGIS/BoundaryConditions/UniformHeatSourceBoundaryCondition.hxx
 * \brief  This file declares the `UniformHeatSourceBoundaryCondition` class
 * \author Thomas Helfer
 * \date   8/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMHEATSOURCEBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMHEATSOURCEBOUNDARYCONDITION_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/densemat.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/BoundaryConditionBase.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionHandle.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  struct FiniteElementDiscretization;
  struct AbstractNonLinearEvolutionProblem;

  /*!
   * \brief a uniform heat source imposed on a set of materials. Its value
   * evolves in time.
   *
   * When the non linear evolution problem the boundary condition is built
   * from declares an axisymmetrical modelling hypothesis, the domain is a
   * solid of revolution whose axis is the z axis: the heat source is
   * weighted by the circumference of the circle described by the integration
   * points, \f$ 2\pi r \f$, where \f$ r \f$ is their radius, i.e. the first
   * coordinate of their position. Boundary conditions built from a finite
   * element discretization are not axisymmetrical: axisymmetrical problems
   * refuse them.
   */
  struct MFEM_MGIS_EXPORT UniformHeatSourceBoundaryCondition final
      : public BoundaryConditionBase {
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters defining the boundary condition:
     * `Material` or `Materials` and `LoadingEvolution`, which is either a
     * string naming a loading evolution registered in `p` or a function
     * returning the imposed values (required)
     * \warning an exception is thrown if `LoadingEvolution` is missing or
     * invalid
     */
    UniformHeatSourceBoundaryCondition(Context& ctx,
                                       AbstractNonLinearEvolutionProblem& p,
                                       const Parameters& params);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] mid: material identifier
     * \param[in] prvalues: function returning the imposed values
     */
    UniformHeatSourceBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type mid,
        std::function<real(const real)> prvalues);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] mid: regular expression selecting the materials by name
     * \param[in] prvalues: function returning the imposed values
     */
    UniformHeatSourceBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view mid,
        std::function<real(const real)> prvalues);
    /*!
     * \brief check the compatibility of the boundary condition with the
     * modelling hypothesis of the problem it is added to
     *
     * The boundary condition built from an axisymmetrical problem is
     * compatible with the axisymmetrical modelling hypotheses, while the
     * boundary condition built from a finite element discretization is not
     * axisymmetrical: it is compatible with the modelling hypotheses which
     * are not axisymmetrical
     */
    [[nodiscard]] bool checkCompatibility(
        const Hypothesis h) const noexcept override;
#ifdef MFEM_USE_MPI
    /*!
     * \brief add the nonlinear form integrator describing the heat source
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
     * \brief add the nonlinear form integrator describing the heat source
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
     * \brief add the linear form integrator describing the heat source at
     * the end of the time step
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
     * \brief add the linear form integrator describing the heat source at
     * the end of the time step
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
     * \brief set the heat source to its value at the end of the time step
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
    UniformHeatSourceBoundaryCondition(
        const UniformHeatSourceBoundaryCondition&) = delete;
    //! \brief move constructor (disabled)
    UniformHeatSourceBoundaryCondition(UniformHeatSourceBoundaryCondition&&) =
        delete;
    //! \brief standard assignment (disabled)
    UniformHeatSourceBoundaryCondition& operator=(
        const UniformHeatSourceBoundaryCondition&) = delete;
    //! \brief move assignment (disabled)
    UniformHeatSourceBoundaryCondition& operator=(
        UniformHeatSourceBoundaryCondition&&) = delete;
    //! \brief destructor
    ~UniformHeatSourceBoundaryCondition() override;

   protected:
    //! \brief internal structure
    struct UniformHeatSourceFormIntegratorBase;
    //! \brief internal structure
    struct UniformHeatSourceLinearFormIntegrator;
    //! \brief internal structure
    struct UniformHeatSourceNonlinearFormIntegrator;
    //! \brief finite element discretization
    const FiniteElementDiscretization finiteElementDiscretization;
    //! \brief list of material identifiers
    std::vector<size_type> mids;
    //! \brief markers of the materials
    mfem::Array<mfem_mgis::size_type> materials_markers;
    //! \brief handle to the loading evolution describing the evolution of the
    //! heat source
    LoadingEvolutionHandle loading_evolution;
    //! \brief if the axisymmetrical hypothesis holds: the domain is a solid
    //! of revolution whose axis is the z axis, so the heat source is weighted
    //! by the circumference of the circle described by the integration points,
    //! \f$ 2\pi r \f$. This flag is set by the constructor taking a non linear
    //! evolution problem, from the modelling hypothesis of the problem
    bool axisymmetrical = false;
    //! \brief underlying integrator
    UniformHeatSourceNonlinearFormIntegrator* const nfi = nullptr;
    //! \brief if the integrator must be freed by the destructor
    bool shallFreeIntegrator = true;
  };  // end of UniformHeatSourceBoundaryCondition

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMHEATSOURCEBOUNDARYCONDITION_HXX \
        */
