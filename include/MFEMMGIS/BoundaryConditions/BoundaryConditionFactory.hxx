/*!
 * \file   include/MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.hxx
 * \brief  This file declares the `BoundaryConditionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_HXX
#define LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_HXX

#include <map>
#include <memory>
#include <string_view>
#include <type_traits>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  /*!
   * \brief interface class for generators of boundary conditions
   *
   * Unlike `AbstractConstraintGenerator`, a generator does not return the
   * generated boundary condition: boundary conditions belong to two
   * unrelated hierarchies, `AbstractBoundaryCondition` and
   * `AbstractDirichletBoundaryCondition`, and the generated boundary
   * condition is added to the problem with the `addBoundaryCondition`
   * overload matching its type.
   */
  struct AbstractBoundaryConditionGenerator {
    /*!
     * \brief generate a boundary condition and add it to the problem
     * \param[in, out] ctx: execution context
     * \param[in] p: non linear evolution problem
     * \param[in] parameters: parameters used to initialize the boundary
     * condition
     * \return true on success
     */
    [[nodiscard]] virtual bool operator()(
        Context& ctx,
        AbstractNonLinearEvolutionProblem& p,
        const Parameters& parameters) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractBoundaryConditionGenerator() noexcept;
  };  // end of struct AbstractBoundaryConditionGenerator

  //! \brief generator suitable for most boundary conditions
  template <typename BoundaryConditionType>
  requires(
      std::derived_from<BoundaryConditionType, AbstractBoundaryCondition> ||
      std::derived_from<BoundaryConditionType,
                        AbstractDirichletBoundaryCondition>) struct
      StandardBoundaryConditionGenerator : AbstractBoundaryConditionGenerator {
    /*!
     * \brief generate a boundary condition of type `BoundaryConditionType`
     * and add it to the problem
     * \param[in, out] ctx: execution context
     * \param[in] p: non linear evolution problem
     * \param[in] parameters: parameters used to initialize the boundary
     * condition
     * \return true on success
     */
    [[nodiscard]] bool operator()(
        Context& ctx,
        AbstractNonLinearEvolutionProblem& p,
        const Parameters& parameters) noexcept override;
    //! \brief destructor
    ~StandardBoundaryConditionGenerator() noexcept override;
  };  // end of struct StandardBoundaryConditionGenerator

  //! \brief abstract factory for boundary conditions
  struct MFEM_MGIS_EXPORT BoundaryConditionFactory {
    //! \return the unique instance of the class
    [[nodiscard]] static BoundaryConditionFactory& get() noexcept;
    //
    //! \brief deleted move constructor
    BoundaryConditionFactory(BoundaryConditionFactory&&) = delete;
    //! \brief deleted copy constructor
    BoundaryConditionFactory(const BoundaryConditionFactory&) = delete;
    //! \brief deleted move assignment
    BoundaryConditionFactory& operator=(BoundaryConditionFactory&&) = delete;
    //! \brief deleted copy assignment
    BoundaryConditionFactory& operator=(const BoundaryConditionFactory&) =
        delete;
    /*!
     * \brief register a new boundary condition
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the boundary condition
     * \param[in] g: generator of the boundary condition
     * \return true on success
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        std::unique_ptr<AbstractBoundaryConditionGenerator> g) noexcept;
    /*!
     * \brief check whether a boundary condition is declared
     * \param[in] n: name of the boundary condition
     * \return true if a boundary condition is declared with this name
     */
    [[nodiscard]] bool contains(std::string_view n) const noexcept;
    /*!
     * \brief generate a boundary condition and add it to the problem
     * \return true on success
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the boundary condition
     * \param[in] p: non linear evolution problem
     * \param[in] parameters: parameters passed to the boundary condition
     */
    [[nodiscard]] bool generate(Context& ctx,
                                std::string_view n,
                                AbstractNonLinearEvolutionProblem& p,
                                const Parameters& parameters) const noexcept;

   private:
    //! \brief default constructor
    BoundaryConditionFactory() noexcept;
    //! \brief destructor
    ~BoundaryConditionFactory();
    //! \brief registered generators
    std::map<std::string,
             std::unique_ptr<AbstractBoundaryConditionGenerator>,
             std::less<>>
        generators;
  };  // end of struct BoundaryConditionFactory

}  // end of namespace mfem_mgis

#include "MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.ixx"

#endif /* LIB_MFEM_MGIS_BOUNDARYCONDITIONS_BOUNDARYCONDITIONFACTORY_HXX */