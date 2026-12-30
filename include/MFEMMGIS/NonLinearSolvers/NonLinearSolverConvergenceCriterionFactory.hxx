/*!
 * \file
 * include/MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.hxx
 * \brief  This file declares the
 * `NonLinearSolverConvergenceCriterionFactory` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_HXX

#include <concepts>
#include <map>
#include <memory>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;
  struct AbstractNonLinearSolverConvergenceCriterion;

  //! \brief interface class for generators of nonlinear solver convergence
  //! criteria
  struct AbstractNonLinearSolverConvergenceCriterionGenerator {
#ifdef MFEM_USE_MPI
    /*!
     * \brief generate a nonlinear solver convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] p: nonlinear problem
     * \param[in] parameters: parameters used to initialize the convergence
     * criterion
     * \return the nonlinear solver convergence criterion
     */
    [[nodiscard]] virtual std::unique_ptr<
        AbstractNonLinearSolverConvergenceCriterion>
    operator()(Context& ctx,
               NonLinearEvolutionProblemImplementation<true>& p,
               const Parameters& parameters) noexcept = 0;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief generate a nonlinear solver convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] p: nonlinear problem
     * \param[in] parameters: parameters used to initialize the convergence
     * criterion
     * \return the nonlinear solver convergence criterion
     */
    [[nodiscard]] virtual std::unique_ptr<
        AbstractNonLinearSolverConvergenceCriterion>
    operator()(Context& ctx,
               NonLinearEvolutionProblemImplementation<false>& p,
               const Parameters& parameters) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractNonLinearSolverConvergenceCriterionGenerator() noexcept;
  };  // end of AbstractNonLinearSolverConvergenceCriterionGenerator

  //! \brief generator suitable for most nonlinear solver convergence criteria
  template <std::derived_from<AbstractNonLinearSolverConvergenceCriterion>
                CriterionType>
  struct StandardNonLinearSolverConvergenceCriterionGenerator
      : AbstractNonLinearSolverConvergenceCriterionGenerator {
#ifdef MFEM_USE_MPI
    /*!
     * \brief generate a nonlinear solver convergence criterion of type
     * `CriterionType`
     * \param[in, out] ctx: execution context
     * \param[in] p: nonlinear problem
     * \param[in] parameters: parameters passed to the constructor of the
     * convergence criterion
     * \return the nonlinear solver convergence criterion
     */
    [[nodiscard]] std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
    operator()(Context& ctx,
               NonLinearEvolutionProblemImplementation<true>& p,
               const Parameters& parameters) noexcept override;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief generate a nonlinear solver convergence criterion of type
     * `CriterionType`
     * \param[in, out] ctx: execution context
     * \param[in] p: nonlinear problem
     * \param[in] parameters: parameters passed to the constructor of the
     * convergence criterion
     * \return the nonlinear solver convergence criterion
     */
    [[nodiscard]] std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
    operator()(Context& ctx,
               NonLinearEvolutionProblemImplementation<false>& p,
               const Parameters& parameters) noexcept override;
    //! \brief destructor
    ~StandardNonLinearSolverConvergenceCriterionGenerator() noexcept override;
  };  // end of StandardNonLinearSolverConvergenceCriterionGenerator

  //! \brief abstract factory for nonlinear solver convergence criteria
  struct MFEM_MGIS_EXPORT NonLinearSolverConvergenceCriterionFactory {
    //! \return the unique instance of the class
    [[nodiscard]] static NonLinearSolverConvergenceCriterionFactory&
    get() noexcept;
    //
    //! \brief deleted move constructor
    NonLinearSolverConvergenceCriterionFactory(
        NonLinearSolverConvergenceCriterionFactory&&) = delete;
    //! \brief deleted copy constructor
    NonLinearSolverConvergenceCriterionFactory(
        const NonLinearSolverConvergenceCriterionFactory&) = delete;
    //! \brief deleted move assignment
    NonLinearSolverConvergenceCriterionFactory& operator=(
        NonLinearSolverConvergenceCriterionFactory&&) = delete;
    //! \brief deleted copy assignment
    NonLinearSolverConvergenceCriterionFactory& operator=(
        const NonLinearSolverConvergenceCriterionFactory&) = delete;
    /*!
     * \brief register a new nonlinear solver convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the nonlinear solver convergence criterion
     * \param[in] g: generator of the nonlinear solver convergence criterion
     * \return true on success
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        std::unique_ptr<AbstractNonLinearSolverConvergenceCriterionGenerator>
            g) noexcept;
#ifdef MFEM_USE_MPI
    /*!
     * \brief generate a nonlinear solver convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the nonlinear solver convergence criterion
     * \param[in] p: non linear evolution problem
     * \param[in] parameters: parameters passed to the convergence criterion
     * \return the requested nonlinear solver convergence criterion
     */
    [[nodiscard]] std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
    generate(Context& ctx,
             std::string_view n,
             NonLinearEvolutionProblemImplementation<true>& p,
             const Parameters& parameters) const noexcept;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief generate a nonlinear solver convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the nonlinear solver convergence criterion
     * \param[in] p: non linear evolution problem
     * \param[in] parameters: parameters passed to the convergence criterion
     * \return the requested nonlinear solver convergence criterion
     */
    [[nodiscard]] std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>
    generate(Context& ctx,
             std::string_view n,
             NonLinearEvolutionProblemImplementation<false>& p,
             const Parameters& parameters) const noexcept;

   private:
    //! \brief default constructor
    NonLinearSolverConvergenceCriterionFactory() noexcept;
    //! \brief destructor
    ~NonLinearSolverConvergenceCriterionFactory();
    //! \brief registered generators
    std::map<
        std::string,
        std::unique_ptr<AbstractNonLinearSolverConvergenceCriterionGenerator>,
        std::less<>>
        generators;
  };  // end of struct NonLinearSolverConvergenceCriterionFactory

}  // end of namespace mfem_mgis

#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.ixx"

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONFACTORY_HXX*/
