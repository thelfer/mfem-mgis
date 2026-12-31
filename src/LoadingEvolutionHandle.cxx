/*!
 * \file   src/LoadingEvolutionHandle.cxx
 * \brief  This file implements the `LoadingEvolutionHandle` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/ConstantLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionHandle.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionManager.hxx"

namespace mfem_mgis {

  LoadingEvolutionHandle::LoadingEvolutionHandle(
      std::shared_ptr<AbstractLoadingEvolution> loading)
      : evolution(std::move(loading)) {
    if (isInvalid(this->evolution)) {
      raise(
          "LoadingEvolutionHandle::LoadingEvolutionHandle: the loading "
          "evolution is null");
    }
  }  // end of LoadingEvolutionHandle::LoadingEvolutionHandle

  LoadingEvolutionHandle::LoadingEvolutionHandle(
      Context& ctx,
      const AbstractNonLinearEvolutionProblem& p,
      const Parameters& params,
      std::string_view n) {
    if (!contains(params, n)) {
      raise(
          "LoadingEvolutionHandle::LoadingEvolutionHandle: required "
          "parameter '" +
          std::string{n} + "' is missing");
    }
    const auto v = mfem_mgis::get(throwing, params, n);
    // the handle is bound to the loading evolution manager of the problem,
    // whatever the form of the parameter is: the binding is used to retrieve
    // the loading evolution lazily and to check that the object holding the
    // handle is not added to another problem
    this->manager = &p.getLoadingEvolutionManager();
    if (is<std::string>(v)) {
      this->name = mfem_mgis::get<std::string>(throwing, v);
    } else if (is<double>(v)) {
      // a raw number is converted to a ConstantLoadingEvolution
      this->evolution = std::make_shared<ConstantLoadingEvolution>(
          mfem_mgis::get<double>(throwing, v));
    } else if (is<std::function<real(const real)>>(v)) {
      const auto& f =
          mfem_mgis::get<std::function<real(const real)>>(throwing, v);
      if (!f) {
        raise(
            "LoadingEvolutionHandle::LoadingEvolutionHandle: the function "
            "provided through parameter '" +
            std::string{n} + "' is empty");
      }
      this->evolution = std::make_shared<FunctionLoadingEvolution>(f);
    } else if (is<Parameters>(v)) {
      // specification of a loading evolution, as in the `addLoadingEvolution`
      // method
      this->evolution =
          makeLoadingEvolution(ctx, v) | ctx.getThrowingFailureHandler();
    } else {
      raise("LoadingEvolutionHandle::LoadingEvolutionHandle: parameter '" +
            std::string{n} +
            "' must be a string, a number, the specification of a loading "
            "evolution or a function");
    }
  }  // end of LoadingEvolutionHandle::LoadingEvolutionHandle

  std::optional<std::shared_ptr<AbstractLoadingEvolution>>
  LoadingEvolutionHandle::get(Context& ctx) const noexcept {
    if ((this->manager != nullptr) && isInvalid(this->evolution)) {
      // the loading evolution is retrieved from the manager the first time
      // it is required; the error messages are registered by the manager
      this->evolution = this->manager->get(ctx, this->name);
      if (isInvalid(this->evolution)) {
        return {};
      }
    }
    return this->evolution;
  }  // end of get

  OptionalReference<const LoadingEvolutionManager>
  LoadingEvolutionHandle::getLoadingEvolutionManager() const noexcept {
    return this->manager;
  }  // end of getLoadingEvolutionManager

  LoadingEvolutionHandle::~LoadingEvolutionHandle() = default;

}  // end of namespace mfem_mgis