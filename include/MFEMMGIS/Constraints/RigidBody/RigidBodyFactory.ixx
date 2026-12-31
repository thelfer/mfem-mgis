/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.ixx
 * \brief  This file implements the methods of the `RigidBodyGenerator` class
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_IXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_IXX

namespace mfem_mgis {

  template <typename BodyType>
  std::optional<RigidBodyHandle> RigidBodyGenerator<BodyType>::operator()(
      Context& ctx, const Parameters& params) noexcept {
    auto body = make_unique<BodyType>(ctx, params);
    if (isInvalid(body)) {
      return {};
    }
    return RigidBodyHandle(std::move(body));
  }  // end of operator()

  template <typename BodyType>
  RigidBodyGenerator<BodyType>::~RigidBodyGenerator() noexcept = default;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_RIGIDBODYFACTORY_IXX */
