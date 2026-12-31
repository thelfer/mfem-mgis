/*!
 * \file   include/MFEMMGIS/Constraints/ConstraintFactory.hxx
 * \brief  This file declares the `ConstraintFactory` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_HXX

#include <map>
#include <memory>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  struct FiniteElementDiscretization;

  //! \brief interface class for generators of multi-point constraints
  struct AbstractConstraintGenerator {
    /*!
     * \brief generate a multi-point constraint
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] parameters: parameters used to initialize the multi-point
     * constraint
     * \return the multi-point constraint
     */
    [[nodiscard]] virtual std::unique_ptr<AbstractConstraint> operator()(
        Context& ctx,
        const FiniteElementDiscretization& fed,
        const Parameters& parameters) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractConstraintGenerator() noexcept;
  };  // end of struct AbstractConstraintGenerator

  //! \brief generator suitable for most multi-point constraints
  template <std::derived_from<AbstractConstraint> ConstraintType>
  struct StandardConstraintGenerator : AbstractConstraintGenerator {
    /*!
     * \brief generate a multi-point constraint of type `ConstraintType`
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] parameters: parameters used to initialize the multi-point
     * constraint
     * \return the multi-point constraint
     */
    [[nodiscard]] std::unique_ptr<AbstractConstraint> operator()(
        Context& ctx,
        const FiniteElementDiscretization& fed,
        const Parameters& parameters) noexcept override;
    //! \brief destructor
    ~StandardConstraintGenerator() noexcept override;
  };  // end of struct StandardConstraintGenerator

  //! \brief abstract factory for multi-point constraints
  struct MFEM_MGIS_EXPORT ConstraintFactory {
    //! \return the unique instance of the class
    [[nodiscard]] static ConstraintFactory& get() noexcept;
    //
    //! \brief deleted move constructor
    ConstraintFactory(ConstraintFactory&&) = delete;
    //! \brief deleted copy constructor
    ConstraintFactory(const ConstraintFactory&) = delete;
    //! \brief deleted move assignment
    ConstraintFactory& operator=(ConstraintFactory&&) = delete;
    //! \brief deleted copy assignment
    ConstraintFactory& operator=(const ConstraintFactory&) = delete;
    /*!
     * \brief register a new multi-point constraint
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the multi-point constraint
     * \param[in] g: generator of the multi-point constraint
     * \return true on success
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        std::unique_ptr<AbstractConstraintGenerator> g) noexcept;
    /*!
     * \brief check whether a multi-point constraint is declared
     * \param[in] n: name of the multi-point constraint
     * \return true if a multi-point constraint is declared with this name
     */
    [[nodiscard]] bool contains(std::string_view n) const noexcept;
    /*!
     * \brief generate a multi-point constraint
     * \return the requested multi-point constraint
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the multi-point constraint
     * \param[in] fed: finite element discretization
     * \param[in] parameters: parameters passed to the multi-point constraint
     */
    [[nodiscard]] std::unique_ptr<AbstractConstraint> generate(
        Context& ctx,
        std::string_view n,
        const FiniteElementDiscretization& fed,
        const Parameters& parameters) const noexcept;

   private:
    //! \brief default constructor
    ConstraintFactory() noexcept;
    //! \brief destructor
    ~ConstraintFactory();
    //! \brief registered generators
    std::map<std::string,
             std::unique_ptr<AbstractConstraintGenerator>,
             std::less<>>
        generators;
  };  // end of struct ConstraintFactory

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Constraints/ConstraintFactory.ixx"

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTFACTORY_HXX */