/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx
 * \brief  This file declares the `RigidBodyFactory` class
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_HXX

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  //! \brief interface for generators of rigid bodies
  struct AbstractRigidBodyGenerator {
    /*!
     * \brief generate a rigid body
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters used to initialize the rigid body
     * \return the rigid body, empty on failure
     */
    [[nodiscard]] virtual std::optional<RigidBodyHandle> operator()(
        Context& ctx, const Parameters& params) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractRigidBodyGenerator() noexcept;
  };  // end of struct AbstractRigidBodyGenerator

  //! \brief generator suitable for most rigid bodies
  template <typename BodyType>
  struct RigidBodyGenerator : AbstractRigidBodyGenerator {
    /*!
     * \brief generate a rigid body of type `BodyType`
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters used to initialize the rigid body
     * \return the rigid body, empty on failure
     */
    [[nodiscard]] std::optional<RigidBodyHandle> operator()(
        Context& ctx, const Parameters& params) noexcept override;
    //! \brief destructor
    ~RigidBodyGenerator() noexcept override;
  };  // end of struct RigidBodyGenerator

  //! \brief abstract factory for rigid bodies
  struct MFEM_MGIS_EXPORT RigidBodyFactory {
    //! \return the unique instance of the class
    [[nodiscard]] static RigidBodyFactory& get() noexcept;
    //
    //! \brief deleted move constructor
    RigidBodyFactory(RigidBodyFactory&&) = delete;
    //! \brief deleted copy constructor
    RigidBodyFactory(const RigidBodyFactory&) = delete;
    //! \brief deleted move assignment
    RigidBodyFactory& operator=(RigidBodyFactory&&) = delete;
    //! \brief deleted copy assignment
    RigidBodyFactory& operator=(const RigidBodyFactory&) = delete;
    /*!
     * \brief register a new rigid body
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the rigid body
     * \param[in] g: generator of the rigid body
     * \return true on success
     */
    [[nodiscard]] bool add(
        Context& ctx,
        std::string_view n,
        std::unique_ptr<AbstractRigidBodyGenerator> g) noexcept;
    /*!
     * \brief generate a rigid body
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the rigid body
     * \param[in] params: parameters passed to the rigid body
     * \return the requested rigid body, empty on failure
     */
    [[nodiscard]] std::optional<RigidBodyHandle> generate(
        Context& ctx,
        std::string_view n,
        const Parameters& params) const noexcept;

   private:
    //! \brief default constructor
    RigidBodyFactory() noexcept;
    //! \brief destructor
    ~RigidBodyFactory();
    //! \brief registered generators
    std::map<std::string,
             std::unique_ptr<AbstractRigidBodyGenerator>,
             std::less<>>
        generators;
  };  // end of struct RigidBodyFactory

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.ixx"

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_HXX */
