/*!
 * \file
 * include/MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx
 * \brief  This file declares the `UniformImposedPressureBoundaryCondition`
 * class
 * \author Thomas Helfer
 * \date   8/06/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX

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
   * \brief a uniform pressure imposed on a set of boundaries. Its value
   * evolves in time.
   *
   * By default, i.e. when the `SmallStrainHypothesis` parameter is false or
   * absent, the pressure is a follower load: the traction applied to the
   * deformed boundary is pulled back to the initial configuration with
   * Nanson's formula, \f$ \vec{t}_0 = -p\,J\mathbf{F}^{-\top}\vec{N} \f$, and
   * the associated load stiffness matrix enters the tangent operator. The
   * integrals are mapped onto the parent coordinates of the boundary elements
   * and computed with the reference jacobian. The load stiffness matrix is
   * not symmetric, hence an unsymmetric linear solver shall be used to solve
   * the linear systems. This formulation cannot be used with the plane stress
   * hypothesis, since the out-of-plane component of the deformation gradient
   * is not known.
   *
   * When the `SmallStrainHypothesis` parameter is true, the boundary
   * condition behaves like its small strain counterpart: the pressure is
   * applied along the normals of the boundary in the initial configuration
   * and it does not follow the deformation. The direct constructors of this
   * class also default to the finite strain formulation; the small strain
   * formulation is obtained by passing `true` as their last argument.
   *
   * When the non linear evolution problem the boundary condition is built
   * from declares an axisymmetrical modelling hypothesis, the boundary is a
   * surface of revolution whose axis is the z axis: the pressure load is
   * weighted by the circumference of the circle described by the integration
   * points, \f$ 2\pi r \f$, where \f$ r \f$ is their radius, i.e. the first
   * coordinate of their position. Boundary conditions built from a finite
   * element discretization are not axisymmetrical: axisymmetrical problems
   * refuse them. One dimensional problems only support the small strain
   * formulation, since the axial component of the deformation gradient is not
   * known.
   */
  struct MFEM_MGIS_EXPORT UniformImposedPressureBoundaryCondition final
      : public BoundaryConditionBase {
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters defining the boundary condition:
     * `Boundary` or `Boundaries` and `LoadingEvolution`, which is either a
     * string naming a loading evolution registered in `p`, a number, the
     * specification of a loading evolution or a function returning the
     * imposed pressure (required), and optionally
     * `SmallStrainHypothesis`, which is false by default, see the class
     * documentation
     * \warning an exception is thrown if `LoadingEvolution` is missing or
     * invalid, or if the finite strain formulation is required whereas the
     * modelling hypothesis of `p` is `PlaneStress`
     */
    UniformImposedPressureBoundaryCondition(
        Context& ctx, AbstractNonLinearEvolutionProblem& p,
        const Parameters& params);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] prvalues: function returning the imposed values
     * \param[in] small_strain_hypothesis: if true, the pressure is applied
     * along the normals of the boundary in the initial configuration and it
     * does not follow the deformation, see the class documentation. It is
     * false by default, so that the pressure follows the deformation
     * \warning an exception is thrown if `prvalues` is empty
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type bid,
        std::function<real(const real)> prvalues,
        const bool small_strain_hypothesis = false);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: id of the boundary
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed pressure
     * \param[in] small_strain_hypothesis: if true, the pressure is applied
     * along the normals of the boundary in the initial configuration and it
     * does not follow the deformation, see the class documentation. It is
     * false by default, so that the pressure follows the deformation
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const size_type bid,
        std::shared_ptr<AbstractLoadingEvolution> loading,
        const bool small_strain_hypothesis = false);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] prvalues: function returning the imposed values
     * \param[in] small_strain_hypothesis: if true, the pressure is applied
     * along the normals of the boundary in the initial configuration and it
     * does not follow the deformation, see the class documentation. It is
     * false by default, so that the pressure follows the deformation
     * \warning an exception is thrown if `prvalues` is empty
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view bid,
        std::function<real(const real)> prvalues,
        const bool small_strain_hypothesis = false);
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] bid: regular expression selecting the boundaries by name
     * \param[in] loading: loading evolution describing the evolution of the
     * imposed pressure
     * \param[in] small_strain_hypothesis: if true, the pressure is applied
     * along the normals of the boundary in the initial configuration and it
     * does not follow the deformation, see the class documentation. It is
     * false by default, so that the pressure follows the deformation
     * \warning an exception is thrown if `loading` is invalid
     */
    UniformImposedPressureBoundaryCondition(
        const FiniteElementDiscretization& fed,
        const std::string_view bid,
        std::shared_ptr<AbstractLoadingEvolution> loading,
        const bool small_strain_hypothesis = false);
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
     * \brief add the bilinear and linear form integrators describing the
     * imposed pressure at the end of the time step: the linear form integrator
     * provides the residual induced by the pressure and the bilinear form
     * integrator provides the associated load stiffness matrix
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
     * \brief add the bilinear and linear form integrators describing the
     * imposed pressure at the end of the time step: the linear form integrator
     * provides the residual induced by the pressure and the bilinear form
     * integrator provides the associated load stiffness matrix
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
    //! \brief base structure of the form integrators added to the forms of the
    //! prediction system
    struct UniformImposedPressurePredictionFormIntegratorBase;
    //! \brief linear form integrator imposing the pressure
    struct UniformImposedPressureLinearFormIntegrator;
    //! \brief bilinear form integrator computing the load stiffness induced by
    //! the pressure
    struct UniformImposedPressureBilinearFormIntegrator;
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
    //! \brief if the small strain hypothesis holds: the pressure does not
    //! follow the deformation and is applied along the normals of the boundary
    //! in the initial configuration
    bool small_strain_hypothesis = false;
    //! \brief if the axisymmetrical hypothesis holds: the boundary is a
    //! surface of revolution whose axis is the z axis, so the pressure load
    //! is weighted by the circumference of the circle described by the
    //! integration points, \f$ 2\pi r \f$. This flag is set by the constructor
    //! taking a non linear evolution problem, from the modelling hypothesis of
    //! the problem
    bool axisymmetrical = false;
    //! \brief underlying integrator
    UniformImposedPressureNonlinearFormIntegrator* const nfi = nullptr;
    //! \brief if the integrator must be freed by the destructor
    bool shallFreeIntegrator = true;
  };  // end of UniformImposedPressureBoundaryCondition

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_UNIFORMIMPOSEDPRESSUREBOUNDARYCONDITION_HXX \
        */
