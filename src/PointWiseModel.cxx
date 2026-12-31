/*!
 * \file   PointWiseModel.cxx
 * \brief  This file implements the `PointWiseModel` class
 * \author Thomas Helfer
 * \date   04/05/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/Model/Model.hxx"
#include "MGIS/Behaviour/Integrate.hxx"
#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PointWiseModel.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  //! \brief validate the parameters and return them: this allows the
  //! constructors to validate the parameters before those are consumed by the
  //! member initializers
  template <typename AllowedKeys>
  static const Parameters& validatedParameters(
      attributes::Throwing may_throw, const Parameters& params,
      const AllowedKeys& allowed) {
    auto validator = ParametersValidator{};
    if constexpr (requires { allowed.begin()->second; }) {
      for (const auto& [k, d] : allowed) {
        validator.add(k, d);
      }
    } else {
      for (const auto& k : allowed) {
        validator.add(k);
      }
    }
    validator.validate(may_throw, params);
    return params;
  }  // end of validatedParameters

  static std::unique_ptr<mgis::model::Model> loadModel(
      attributes::Throwing, const Parameters& parameters) {
    const auto library = get<std::string>(throwing, parameters, "Library");
    const auto model = get<std::string>(throwing, parameters, "Model");
    const auto hypothesis = mgis::behaviour::fromString(
        get<std::string>(throwing, parameters, "Hypothesis"));
    return std::make_unique<mgis::model::Model>(
        mgis::model::load(library, model, hypothesis));
  }  // end of loadModel

  std::map<std::string, std::string>
  PointWiseModel::getParametersDescription() noexcept {
    auto descriptions = ModelBase::getParametersDescription();
    descriptions.insert(
        {{"Library", "path to the library containing the model"},
         {"Model", "model to be loaded"},
         {"Hypothesis", "modelling hypothesis"}});
    return descriptions;
  }  // end of getParametersDescription

  PointWiseModel::PointWiseModel(Context& ctx,
                                 const PartialQuadratureSpace& qspace,
                                 const Parameters& parameters)
      : ModelBase(ctx, qspace.getFiniteElementDiscretization()
                               .getFiniteElementSpacesManager()),
        Material(qspace,
                 loadModel(throwing,
                           validatedParameters(
                               throwing, parameters,
                               PointWiseModel::getParametersDescription()))) {
  }  // end of PointWiseModel

  std::string PointWiseModel::getName() const noexcept {
    return this->b.function;
  }

  Material& PointWiseModel::getMaterial() noexcept { return *this; }

  const Material& PointWiseModel::getMaterial() const noexcept { return *this; }

  std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
  PointWiseModel::computeNextState(Context& ctx, const TimeStep& ts) noexcept {
    auto [s, ooutput] = ModelBase::computeNextState(ctx, ts);
    if (!s.shallContinue()) {
      return {s, ooutput};
    }
    const auto opts = mgis::behaviour::BehaviourIntegrationOptions{
        .integration_type =
            mgis::behaviour::IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR,
        .compute_speed_of_sound = false};  // end of BehaviourIntegrationOptions
    const auto r = mgis::behaviour::integrate(*this, opts, ts.dt);
    if (r.exit_status == 0) {
      s.update(ExitStatus::unreliableResults);
    } else if (r.exit_status != 1) {
      s.update(ExitStatus::recoverableError);
    }
#ifdef MFEM_USE_MPI
    const auto& fed =
        this->getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      s.synchronize(getMPICommunicator(fed));
    }
#endif /* MFEM_USE_MPI */
    if (!s.shallContinue()) {
      if (!r.error_message.empty()) {
        std::ignore = ctx.registerErrorMessage(r.error_message);
      } else {
        std::ignore =
            ctx.registerErrorMessage("point wise model integration failed");
      }
      return {ExitStatus::recoverableError, {}};
    }
    return {s, ooutput};
  }  // end of computeNextState

  bool PointWiseModel::update(Context& ctx) noexcept {
    if (!ModelBase::update(ctx)) {
      return false;
    }
    mgis::behaviour::update(*this);
    return true;
  }  // end of update

  bool PointWiseModel::revert(Context& ctx) noexcept {
    if (!ModelBase::revert(ctx)) {
      return false;
    }
    mgis::behaviour::revert(*this);
    return true;
  }  // end of revert

  PointWiseModel::~PointWiseModel() noexcept = default;

}  // end of namespace mfem_mgis
