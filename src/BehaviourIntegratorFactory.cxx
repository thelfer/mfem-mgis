/*!
 * \file   src/BehaviourIntegratorFactory.cxx
 * \brief  This file implements the `BehaviourIntegratorFactory` class
 * \author Thomas Helfer
 * \date   13/10/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/Behaviour/Variable.hxx"
#include "MFEMMGIS/BehaviourIntegratorFactory.hxx"
#include "MFEMMGIS/BehaviourIntegratorBase.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IsotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/BidimensionalMicromorphicDamageBehaviourIntegrator.hxx"
#include "MFEMMGIS/OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator.hxx"
#include "MFEMMGIS/TridimensionalMicromorphicDamageBehaviourIntegrator.hxx"
#include "MFEMMGIS/TransientHeatTransferBehaviourIntegrator.hxx"
#include "MFEMMGIS/Faltus2026RegularizedBehaviourIntegrators.hxx"
#ifdef MGIS_HAVE_TFEL
#include "MFEMMGIS/FBarBehaviourIntegrators.hxx"
#endif /* MGIS_HAVE_TFEL */

namespace mfem_mgis {

  /*!
   * \brief name of the parameter used to set the reference thermodynamic
   * force amplitude of a behaviour integrator
   */
  static constexpr std::string_view ReferenceThermodynamicForceAmplitude =
      "ReferenceThermodynamicForceAmplitude";

  /*!
   * \brief extract the reference thermodynamic force amplitudes from the
   * given parameters
   * \param[in, out] ctx: execution context
   * \param[in] params: parameters
   * \param[in] b: behaviour supported by the behaviour integrator
   * \return a map stating, for some thermodynamic forces declared by the
   * behaviour, their reference amplitude if the parameter is set, an empty
   * optional otherwise
   *
   * The `ReferenceThermodynamicForceAmplitude` parameter must be a
   * dictionary with a unique entry, whose value is a dictionary holding
   * either:
   * - the `Value` key, associated with a positive value, which can only be
   *   used if the behaviour declares a unique thermodynamic force,
   * - the `Values` key, associated with a dictionary mapping the name of
   *   some thermodynamic forces declared by the behaviour to their
   *   reference amplitude. The thermodynamic forces that are not provided
   *   do not contribute to the reference elementary residual norm. This
   *   dictionary must contain at least one entry.
   *
   * These two keys are mutually exclusive.
   *
   * \note an empty optional is also returned when an error occurs, in which
   * case an error message is registered in the execution context. This
   * function must therefore be called only if the
   * `ReferenceThermodynamicForceAmplitude` parameter is set.
   */
  [[nodiscard]] static std::optional<std::map<std::string, real>>
  extractReferenceThermodynamicForceAmplitudes(Context& ctx,
                                               const Parameters& params,
                                               const Behaviour& b) noexcept {
    const auto osubparams = extract(ctx, params,
                                    std::vector<std::string>{std::string{
                                        ReferenceThermodynamicForceAmplitude}});
    if (isInvalid(osubparams)) {
      return {};
    }
    const auto ofa = extractFactoryArgument(ctx, *osubparams);
    if (isInvalid(ofa)) {
      return {};
    }
    if (!checkParameters(
            ctx, ofa->second,
            std::map<std::string, std::string>{
                {"Value",
                 "reference thermodynamic force amplitude, valid only if the "
                 "behaviour declares a unique thermodynamic force"},
                {"Values",
                 "map stating, for each thermodynamic force declared by the "
                 "behaviour, its reference amplitude"}})) {
      return {};
    }
    const auto has_value = contains(ofa->second, "Value");
    const auto has_values = contains(ofa->second, "Values");
    if (has_value && has_values) {
      return ctx.registerErrorMessage(
          "the Value and Values parameters are mutually exclusive");
    }
    if (!has_value && !has_values) {
      return ctx.registerErrorMessage(
          "either the Value or the Values parameter must be provided");
    }
    auto amplitudes = std::map<std::string, real>{};
    if (has_value) {
      const auto ov = get<real>(ctx, ofa->second, "Value");
      if (isInvalid(ov)) {
        return {};
      }
      if (*ov <= real{}) {
        std::ignore = ctx.registerErrorMessage(
            "the value of the reference thermodynamic force amplitude must be "
            "positive");
        return {};
      }
      if (b.thermodynamic_forces.size() != 1) {
        return ctx.registerErrorMessage(
            "the Value parameter can only be used if the behaviour declares a "
            "unique thermodynamic force");
      }
      amplitudes[b.thermodynamic_forces.front().name] = *ov;
    } else {
      const auto ovalues = get<Parameters>(ctx, ofa->second, "Values");
      if (isInvalid(ovalues)) {
        return {};
      }
      if (ovalues->empty()) {
        return ctx.registerErrorMessage(
            "the Values parameter must contain at least one entry");
      }
      for (const auto& [n, v] : *ovalues) {
        std::ignore = v;
        const auto ov = get<real>(ctx, *ovalues, n);
        if (isInvalid(ov)) {
          return {};
        }
        if (*ov <= real{}) {
          std::ignore = ctx.registerErrorMessage(
              "the reference amplitude of the thermodynamic force '" + n +
              "' must be positive");
          return {};
        }
        amplitudes[n] = *ov;
      }
      for (const auto& [n, v] : amplitudes) {
        std::ignore = v;
        if (!mgis::behaviour::contains(b.thermodynamic_forces, n)) {
          return ctx.registerErrorMessage(
              "the behaviour does not declare a thermodynamic force named '" +
              n + "'");
        }
      }
    }
    return amplitudes;
  }  // end of extractReferenceThermodynamicForceAmplitudes

  // this function is a friend of BehaviourIntegratorBase, see its declaration
  // in include/MFEMMGIS/BehaviourIntegratorBase.hxx
  [[nodiscard]] bool setReferenceThermodynamicForceAmplitudes(
      Context& ctx,
      const std::optional<std::map<std::string, real>>& amplitudes,
      const std::unique_ptr<AbstractBehaviourIntegrator>& bi) noexcept {
    if (!isValid(amplitudes)) {
      return true;
    }
    if (bi == nullptr) {
      return ctx.registerErrorMessage("invalid behaviour integrator");
    }
    auto* const base = dynamic_cast<BehaviourIntegratorBase*>(bi.get());
    if (base == nullptr) {
      return ctx.registerErrorMessage(
          "the behaviour integrator does not support the " +
          std::string{ReferenceThermodynamicForceAmplitude} + " parameter");
    }
    return base->setReferenceThermodynamicForceAmplitudes(ctx, *amplitudes);
  }  // end of setReferenceThermodynamicForceAmplitudes

  /*!
   * \brief generate a behaviour integrator using the given generator, after
   * having extracted the reference thermodynamic force amplitudes from the
   * given parameters, if the `ReferenceThermodynamicForceAmplitude` parameter
   * is set
   *
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] m: material attribute
   * \param[in] b: behaviour
   * \param[in] params: parameters
   * \param[in] generator: generator of the behaviour integrator
   * \return the generated behaviour integrator, a null pointer on failure
   */
  template <typename GeneratorType>
  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generateBehaviourIntegratorWithReferenceAmplitudes(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params,
      GeneratorType&& generator) noexcept {
    std::optional<std::map<std::string, real>> amplitudes;
    if (contains(params, ReferenceThermodynamicForceAmplitude)) {
      amplitudes =
          extractReferenceThermodynamicForceAmplitudes(ctx, params, *b);
      if (isInvalid(amplitudes)) {
        return {};  // the error message has been registered
      }
    }
    std::unique_ptr<AbstractBehaviourIntegrator> bi =
        generator(fed, m, std::move(b));
    if (isInvalid(bi)) {
      return {};
    }
    if (!setReferenceThermodynamicForceAmplitudes(ctx, amplitudes, bi)) {
      return {};
    }
    return bi;
  }  // end of generateBehaviourIntegratorWithReferenceAmplitudes

  /*!
   * \brief declare behaviour integrators valid for all modelling hypotheses
   *
   * \tparam H: modelling hypothesis
   */
  template <Hypothesis H>
  static void fillWithDefaultBehaviourIntegrators(BehaviourIntegratorFactory&) {
  }  // end of fillWithDefaultBehaviourIntegrators

  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generateTridimensionalMechanicalBehaviourIntegratorsImpl(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    if (!checkParameters(
            ctx, params,
            std::map<std::string, std::string>{
                {"Regularization", "Regularization method (optional)"},
                {"ReferenceThermodynamicForceAmplitude",
                 "reference thermodynamic force amplitude (optional)"}})) {
      return {};
    }
    if (contains(params, "Regularization")) {
      const auto oreg_params = get<Parameters>(ctx, params, "Regularization");
      if (isInvalid(oreg_params)) {
        return {};
      }
      const auto ofa = extractFactoryArgument(ctx, *oreg_params);
      if (isInvalid(ofa)) {
        return {};
      }
      if ((ofa->first != "Faltus2026") && (ofa->first != "FBar")) {
        return ctx.registerErrorMessage(
            "invalid regularisation '" + ofa->first +
            "'. The only valid regularisations are 'FBar' and 'Faltus2026'");
      }
      if (ofa->first == "Faltus2026") {
        return generateTridimensionalFaltus2026RegularizedMechanicalBehaviourIntegrators(
            ctx, fed, m, std::move(b), ofa->second);
      }
#ifdef MGIS_HAVE_TFEL
      return generateTridimensionalFBarBehaviourIntegrators(
          ctx, fed, m, std::move(b), ofa->second);
#else
      return ctx.registerErrorMessage(
          "the 'FBar' regularisation is not available as TFEL support is not "
          "enabled in MGIS");
#endif
    }
    if (b->btype == Behaviour::STANDARDSTRAINBASEDBEHAVIOUR) {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicTridimensionalStandardSmallStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    } else if (b->btype != Behaviour::STANDARDFINITESTRAINBEHAVIOUR) {
      return ctx.registerErrorMessage("invalid behaviour type");
    }
    auto bi = [&]() -> std::unique_ptr<AbstractBehaviourIntegrator> {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicTridimensionalStandardFiniteStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    }();
    if (isInvalid(bi)) {
      return {};
    }
    const auto F = std::array<real, 9u>{1, 1, 1, 0, 0, 0, 0, 0, 0};
    // getMaterial can't fail here
    bi->getMaterial(ctx)->setMacroscopicGradients(F);
    return bi;
  }  // end of generateTridimensionalMechanicalBehaviourIntegratorsImpl

  /*!
   * \brief declare behaviour integrators valid for the tridimensional
   * hypothesis
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] m: material attribute
   * \param[in] b: behaviour
   * \param[in] params: parameters
   * \return the generated behaviour integrator, a null pointer on failure
   */
  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generateTridimensionalMechanicalBehaviourIntegrators(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    std::optional<std::map<std::string, real>> amplitudes;
    if (contains(params, ReferenceThermodynamicForceAmplitude)) {
      amplitudes =
          extractReferenceThermodynamicForceAmplitudes(ctx, params, *b);
      if (isInvalid(amplitudes)) {
        return {};  // the error message has been registered
      }
    }
    auto bi = generateTridimensionalMechanicalBehaviourIntegratorsImpl(
        ctx, fed, m, std::move(b), params);
    if (isInvalid(bi)) {
      return {};
    }
    if (!setReferenceThermodynamicForceAmplitudes(ctx, amplitudes, bi)) {
      return {};
    }
    return bi;
  }  // end of generateTridimensionalMechanicalBehaviourIntegrators

  /*!
   * \brief explicit specialisation for the tridimensional case
   * \param[in, out] f: factory
   */
  template <>
  void buildFactory<Hypothesis::TRIDIMENSIONAL>(BehaviourIntegratorFactory& f) {
    auto reg_ctx = Context{};
    auto or_die = reg_ctx.getFatalFailureHandler();
    fillWithDefaultBehaviourIntegrators<Hypothesis::TRIDIMENSIONAL>(f);
    f.addGenerator(reg_ctx, "Mechanics",
                   generateTridimensionalMechanicalBehaviourIntegrators) |
        or_die;
    f.addGenerator(
        may_abort, "StationaryNonLinearHeatTransfer",
        [](const FiniteElementDiscretization& fed, const size_type m,
           std::unique_ptr<const Behaviour> b)
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          if (b->btype != Behaviour::GENERALBEHAVIOUR) {
            raise("invalid behaviour type");
          }
          if (b->symmetry == Behaviour::ISOTROPIC) {
            return std::make_unique<
                IsotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator>(
                fed, m, std::move(b));
          }
          return std::make_unique<
              OrthotropicTridimensionalStationaryNonLinearHeatTransferBehaviourIntegrator>(
              fed, m, std::move(b));
        });
    f.addGenerator(
        may_abort, "TransientHeatTransfer",
        [](const FiniteElementDiscretization& fed, const size_type m,
           std::unique_ptr<const Behaviour> b)
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          if (b->btype != Behaviour::GENERALBEHAVIOUR) {
            raise("invalid behaviour type");
          }
          return std::make_unique<TransientHeatTransferBehaviourIntegrator>(
              fed, m, std::move(b));
        });
    f.addGenerator(
        may_abort, "MicromorphicDamage",  //
        [](Context& ctx, const FiniteElementDiscretization& fed,
           const size_type m, std::unique_ptr<const Behaviour> b,
           const Parameters& params) noexcept
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          return generateBehaviourIntegratorWithReferenceAmplitudes(
              ctx, fed, m, std::move(b), params,
              [](const FiniteElementDiscretization& nfed, const size_type nm,
                 std::unique_ptr<const Behaviour> nb) {
                return std::make_unique<
                    TridimensionalMicromorphicDamageBehaviourIntegrator>(
                    nfed, nm, std::move(nb));
              });
        });
  }  // end of buildFactory

  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generatePlaneStrainMechanicalBehaviourIntegratorsImpl(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    if (!checkParameters(
            ctx, params,
            std::map<std::string, std::string>{
                {"Regularization", "Regularization method (optional)"},
                {"ReferenceThermodynamicForceAmplitude",
                 "reference thermodynamic force amplitude (optional)"}})) {
      return {};
    }
    if (contains(params, "Regularization")) {
      const auto oreg_params = get<Parameters>(ctx, params, "Regularization");
      if (isInvalid(oreg_params)) {
        return {};
      }
      const auto ofa = extractFactoryArgument(ctx, *oreg_params);
      if (isInvalid(ofa)) {
        return {};
      }
      if ((ofa->first != "Faltus2026") && (ofa->first != "FBar")) {
        return ctx.registerErrorMessage(
            "invalid regularisation '" + ofa->first +
            "'. The only valid regularisations are 'FBar' and 'Faltus2026'");
      }
      if (ofa->first == "Faltus2026") {
        return generatePlaneStrainFaltus2026RegularizedMechanicalBehaviourIntegrators(
            ctx, fed, m, std::move(b), ofa->second);
      }
#ifdef MGIS_HAVE_TFEL
      return generatePlaneStrainFBarBehaviourIntegrators(
          ctx, fed, m, std::move(b), ofa->second);
#else
      return ctx.registerErrorMessage(
          "the 'FBar' regularisation is not available as TFEL support is not "
          "enabled in MGIS");
#endif
    }
    if (b->btype == Behaviour::STANDARDSTRAINBASEDBEHAVIOUR) {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicPlaneStrainStandardSmallStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    } else if (b->btype != Behaviour::STANDARDFINITESTRAINBEHAVIOUR) {
      return ctx.registerErrorMessage("invalid behaviour type");
    }
    auto bi = [&]() -> std::unique_ptr<AbstractBehaviourIntegrator> {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicPlaneStrainStandardFiniteStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    }();
    if (isInvalid(bi)) {
      return {};
    }
    const auto F = std::array<real, 5u>{1, 1, 1, 0, 0};
    // getMaterial can't fail here
    bi->getMaterial(ctx)->setMacroscopicGradients(F);
    return bi;
  }  // end of generatePlaneStrainMechanicalBehaviourIntegratorsImpl

  /*!
   * \brief declare behaviour integrators valid for the plane strain
   * hypothesis
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] m: material attribute
   * \param[in] b: behaviour
   * \param[in] params: parameters
   * \return the generated behaviour integrator, a null pointer on failure
   */
  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generatePlaneStrainMechanicalBehaviourIntegrators(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    std::optional<std::map<std::string, real>> amplitudes;
    if (contains(params, ReferenceThermodynamicForceAmplitude)) {
      amplitudes =
          extractReferenceThermodynamicForceAmplitudes(ctx, params, *b);
      if (isInvalid(amplitudes)) {
        return {};  // the error message has been registered
      }
    }
    auto bi = generatePlaneStrainMechanicalBehaviourIntegratorsImpl(
        ctx, fed, m, std::move(b), params);
    if (isInvalid(bi)) {
      return {};
    }
    if (!setReferenceThermodynamicForceAmplitudes(ctx, amplitudes, bi)) {
      return {};
    }
    return bi;
  }  // end of generatePlaneStrainMechanicalBehaviourIntegrators

  /*!
   * \brief explicit specialisation for the plane strain case
   * \param[in, out] f: factory
   */
  template <>
  void buildFactory<Hypothesis::PLANESTRAIN>(BehaviourIntegratorFactory& f) {
    auto reg_ctx = Context{};
    auto or_die = reg_ctx.getFatalFailureHandler();
    fillWithDefaultBehaviourIntegrators<Hypothesis::PLANESTRAIN>(f);
    f.addGenerator(reg_ctx, "Mechanics",
                   generatePlaneStrainMechanicalBehaviourIntegrators) |
        or_die;
    f.addGenerator(
        may_abort, "StationaryNonLinearHeatTransfer",
        [](const FiniteElementDiscretization& fed, const size_type m,
           std::unique_ptr<const Behaviour> b)
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          if (b->btype != Behaviour::GENERALBEHAVIOUR) {
            raise("invalid behaviour type");
          }
          if (b->symmetry == Behaviour::ISOTROPIC) {
            return std::make_unique<
                IsotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator>(
                fed, m, std::move(b));
          }
          return std::make_unique<
              OrthotropicPlaneStrainStationaryNonLinearHeatTransferBehaviourIntegrator>(
              fed, m, std::move(b));
        });
    f.addGenerator(
        may_abort,
        "MicromorphicDamage",  //
        [](Context& ctx, const FiniteElementDiscretization& fed,
           const size_type m, std::unique_ptr<const Behaviour> b,
           const Parameters& params) noexcept
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          return generateBehaviourIntegratorWithReferenceAmplitudes(
              ctx, fed, m, std::move(b), params,
              [](const FiniteElementDiscretization& nfed, const size_type nm,
                 std::unique_ptr<const Behaviour> nb)
                  -> std::unique_ptr<AbstractBehaviourIntegrator> {
                if (nb->symmetry == Behaviour::ISOTROPIC) {
                  return std::make_unique<
                      BidimensionalMicromorphicDamageBehaviourIntegrator>(
                      nfed, nm, std::move(nb));
                }
                return std::make_unique<
                    OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator>(
                    nfed, nm, std::move(nb));
              });
        });
  }  // end of buildFactory

  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generatePlaneStressMechanicalBehaviourIntegratorsImpl(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    if (!checkParameters(
            ctx, params,
            std::map<std::string, std::string>{
                {"Regularization", "Regularization method (optional)"},
                {"ReferenceThermodynamicForceAmplitude",
                 "reference thermodynamic force amplitude (optional)"}})) {
      return {};
    }
    if (contains(params, "Regularization")) {
      const auto oreg_params = get<Parameters>(ctx, params, "Regularization");
      if (isInvalid(oreg_params)) {
        return {};
      }
      const auto ofa = extractFactoryArgument(ctx, *oreg_params);
      if (isInvalid(ofa)) {
        return {};
      }
      if (ofa->first != "Faltus2026") {
        return ctx.registerErrorMessage(
            "invalid regularisation '" + ofa->first +
            "'. The only valid regularisation is 'Faltus2026'");
      }
      return generatePlaneStressFaltus2026RegularizedMechanicalBehaviourIntegrators(
          ctx, fed, m, std::move(b), ofa->second);
    }
    if (b->btype == Behaviour::STANDARDSTRAINBASEDBEHAVIOUR) {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicPlaneStressStandardSmallStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    } else if (b->btype != Behaviour::STANDARDFINITESTRAINBEHAVIOUR) {
      return ctx.registerErrorMessage("invalid behaviour type");
    }
    auto bi = [&]() -> std::unique_ptr<AbstractBehaviourIntegrator> {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicPlaneStressStandardFiniteStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    }();
    if (isInvalid(bi)) {
      return {};
    }
    const auto F = std::array<real, 5u>{1, 1, 1, 0, 0};
    // getMaterial can't fail here
    bi->getMaterial(ctx)->setMacroscopicGradients(F);
    return bi;
  }  // end of generatePlaneStressMechanicalBehaviourIntegratorsImpl

  /*!
   * \brief declare behaviour integrators valid for the plane stress
   * hypothesis
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] m: material attribute
   * \param[in] b: behaviour
   * \param[in] params: parameters
   * \return the generated behaviour integrator, a null pointer on failure
   */
  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generatePlaneStressMechanicalBehaviourIntegrators(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    std::optional<std::map<std::string, real>> amplitudes;
    if (contains(params, ReferenceThermodynamicForceAmplitude)) {
      amplitudes =
          extractReferenceThermodynamicForceAmplitudes(ctx, params, *b);
      if (isInvalid(amplitudes)) {
        return {};  // the error message has been registered
      }
    }
    auto bi = generatePlaneStressMechanicalBehaviourIntegratorsImpl(
        ctx, fed, m, std::move(b), params);
    if (isInvalid(bi)) {
      return {};
    }
    if (!setReferenceThermodynamicForceAmplitudes(ctx, amplitudes, bi)) {
      return {};
    }
    return bi;
  }  // end of generatePlaneStressMechanicalBehaviourIntegrators

  /*!
   * \brief explicit specialisation for the plane stress case
   * \param[in, out] f: factory
   */
  template <>
  void buildFactory<Hypothesis::PLANESTRESS>(BehaviourIntegratorFactory& f) {
    auto reg_ctx = Context{};
    auto or_die = reg_ctx.getFatalFailureHandler();
    fillWithDefaultBehaviourIntegrators<Hypothesis::PLANESTRESS>(f);
    f.addGenerator(reg_ctx, "Mechanics",
                   generatePlaneStressMechanicalBehaviourIntegrators) |
        or_die;
    f.addGenerator(
        may_abort, "StationaryNonLinearHeatTransfer",
        [](const FiniteElementDiscretization& fed, const size_type m,
           std::unique_ptr<const Behaviour> b)
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          if (b->btype != Behaviour::GENERALBEHAVIOUR) {
            raise("invalid behaviour type");
          }
          if (b->symmetry == Behaviour::ISOTROPIC) {
            return std::make_unique<
                IsotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator>(
                fed, m, std::move(b));
          }
          return std::make_unique<
              OrthotropicPlaneStressStationaryNonLinearHeatTransferBehaviourIntegrator>(
              fed, m, std::move(b));
        });
    f.addGenerator(
        may_abort,
        "MicromorphicDamage",  //
        [](Context& ctx, const FiniteElementDiscretization& fed,
           const size_type m, std::unique_ptr<const Behaviour> b,
           const Parameters& params) noexcept
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          return generateBehaviourIntegratorWithReferenceAmplitudes(
              ctx, fed, m, std::move(b), params,
              [](const FiniteElementDiscretization& nfed, const size_type nm,
                 std::unique_ptr<const Behaviour> nb)
                  -> std::unique_ptr<AbstractBehaviourIntegrator> {
                if (nb->symmetry == Behaviour::ISOTROPIC) {
                  return std::make_unique<
                      BidimensionalMicromorphicDamageBehaviourIntegrator>(
                      nfed, nm, std::move(nb));
                }
                return std::make_unique<
                    OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator>(
                    nfed, nm, std::move(nb));
              });
        });
  }  // end of buildFactory

  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generateAxisymmetricalMechanicalBehaviourIntegratorsImpl(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    if (!checkParameters(
            ctx, params,
            std::map<std::string, std::string>{
                {"Regularization", "Regularization method (optional)"},
                {"ReferenceThermodynamicForceAmplitude",
                 "reference thermodynamic force amplitude (optional)"}})) {
      return {};
    }
    if (contains(params, "Regularization")) {
      const auto oreg_params = get<Parameters>(ctx, params, "Regularization");
      if (isInvalid(oreg_params)) {
        return {};
      }
      const auto ofa = extractFactoryArgument(ctx, *oreg_params);
      if (isInvalid(ofa)) {
        return {};
      }
      if ((ofa->first != "Faltus2026") && (ofa->first != "FBar")) {
        return ctx.registerErrorMessage(
            "invalid regularisation '" + ofa->first +
            "'. The only valid regularisations are 'FBar' and 'Faltus2026'");
      }
      if (ofa->first == "Faltus2026") {
        return generateAxisymmetricalFaltus2026RegularizedMechanicalBehaviourIntegrators(
            ctx, fed, m, std::move(b), ofa->second);
      }
#ifdef MGIS_HAVE_TFEL
      return generateAxisymmetricalFBarBehaviourIntegrators(
          ctx, fed, m, std::move(b), ofa->second);
#else
      return ctx.registerErrorMessage(
          "the 'FBar' regularisation is not available as TFEL support is not "
          "enabled in MGIS");
#endif
    }
    if (b->btype == Behaviour::STANDARDSTRAINBASEDBEHAVIOUR) {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    } else if (b->btype != Behaviour::STANDARDFINITESTRAINBEHAVIOUR) {
      return ctx.registerErrorMessage("invalid behaviour type");
    }
    auto bi = [&]() -> std::unique_ptr<AbstractBehaviourIntegrator> {
      if (b->symmetry == Behaviour::ISOTROPIC) {
        return make_unique<
            IsotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator>(
            ctx, fed, m, std::move(b));
      }
      return make_unique<
          OrthotropicAxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegrator>(
          ctx, fed, m, std::move(b));
    }();
    if (isInvalid(bi)) {
      return {};
    }
    const auto F = std::array<real, 5u>{1, 1, 1, 0, 0};
    // getMaterial can't fail here
    bi->getMaterial(ctx)->setMacroscopicGradients(F);
    return bi;
  }  // end of generateAxisymmetricalMechanicalBehaviourIntegratorsImpl

  /*!
   * \brief declare behaviour integrators valid for the axisymmetrical
   * hypothesis
   * \param[in, out] ctx: execution context
   * \param[in] fed: finite element discretization
   * \param[in] m: material attribute
   * \param[in] b: behaviour
   * \param[in] params: parameters
   * \return the generated behaviour integrator, a null pointer on failure
   */
  [[nodiscard]] static std::unique_ptr<AbstractBehaviourIntegrator>
  generateAxisymmetricalMechanicalBehaviourIntegrators(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) noexcept {
    std::optional<std::map<std::string, real>> amplitudes;
    if (contains(params, ReferenceThermodynamicForceAmplitude)) {
      amplitudes =
          extractReferenceThermodynamicForceAmplitudes(ctx, params, *b);
      if (isInvalid(amplitudes)) {
        return {};  // the error message has been registered
      }
    }
    auto bi = generateAxisymmetricalMechanicalBehaviourIntegratorsImpl(
        ctx, fed, m, std::move(b), params);
    if (isInvalid(bi)) {
      return {};
    }
    if (!setReferenceThermodynamicForceAmplitudes(ctx, amplitudes, bi)) {
      return {};
    }
    return bi;
  }  // end of generateAxisymmetricalMechanicalBehaviourIntegrators

  /*!
   * \brief explicit specialisation for the axisymmetrical case
   * \param[in, out] f: factory
   */
  template <>
  void buildFactory<Hypothesis::AXISYMMETRICAL>(BehaviourIntegratorFactory& f) {
    auto reg_ctx = Context{};
    auto or_die = reg_ctx.getFatalFailureHandler();
    fillWithDefaultBehaviourIntegrators<Hypothesis::AXISYMMETRICAL>(f);
    f.addGenerator(reg_ctx, "Mechanics",
                   generateAxisymmetricalMechanicalBehaviourIntegrators) |
        or_die;
    f.addGenerator(
        may_abort, "StationaryNonLinearHeatTransfer",
        [](const FiniteElementDiscretization& fed, const size_type m,
           std::unique_ptr<const Behaviour> b)
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          if (b->btype != Behaviour::GENERALBEHAVIOUR) {
            raise("invalid behaviour type");
          }
          if (b->symmetry == Behaviour::ISOTROPIC) {
            return std::make_unique<
                IsotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator>(
                fed, m, std::move(b));
          }
          return std::make_unique<
              OrthotropicAxisymmetricalStationaryNonLinearHeatTransferBehaviourIntegrator>(
              fed, m, std::move(b));
        });
    f.addGenerator(
        may_abort,
        "MicromorphicDamage",  //
        [](Context& ctx, const FiniteElementDiscretization& fed,
           const size_type m, std::unique_ptr<const Behaviour> b,
           const Parameters& params) noexcept
            -> std::unique_ptr<AbstractBehaviourIntegrator> {
          return generateBehaviourIntegratorWithReferenceAmplitudes(
              ctx, fed, m, std::move(b), params,
              [](const FiniteElementDiscretization& nfed, const size_type nm,
                 std::unique_ptr<const Behaviour> nb)
                  -> std::unique_ptr<AbstractBehaviourIntegrator> {
                if (nb->symmetry == Behaviour::ISOTROPIC) {
                  return std::make_unique<
                      BidimensionalMicromorphicDamageBehaviourIntegrator>(
                      nfed, nm, std::move(nb));
                }
                return std::make_unique<
                    OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator>(
                    nfed, nm, std::move(nb));
              });
        });
  }  // end of buildFactory

  template <Hypothesis H>
  void BehaviourIntegratorFactory::addFactory(
      std::map<Hypothesis, std::unique_ptr<BehaviourIntegratorFactory>>&
          factories) {
    auto f = std::unique_ptr<BehaviourIntegratorFactory>(
        new BehaviourIntegratorFactory);
    buildFactory<H>(*f);
    factories.insert({H, std::move(f)});
  }  // end of addFactory

  std::map<Hypothesis, std::unique_ptr<BehaviourIntegratorFactory>>
  BehaviourIntegratorFactory::buildFactories() {
    auto factories =
        std::map<Hypothesis, std::unique_ptr<BehaviourIntegratorFactory>>{};
    //     addFactory<Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN>(factories);
    //     addFactory<Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRESS>(factories);
    BehaviourIntegratorFactory::addFactory<Hypothesis::AXISYMMETRICAL>(
        factories);
    BehaviourIntegratorFactory::addFactory<Hypothesis::PLANESTRESS>(factories);
    BehaviourIntegratorFactory::addFactory<Hypothesis::PLANESTRAIN>(factories);
    //     addFactory<Hypothesis::GENERALISEDPLANESTRAIN>(factories);
    BehaviourIntegratorFactory::addFactory<Hypothesis::TRIDIMENSIONAL>(
        factories);
    return factories;
  }  // end of BehaviourIntegratorFactory::buildFactories()

  OptionalReference<BehaviourIntegratorFactory> BehaviourIntegratorFactory::get(
      Context& ctx, const Hypothesis h) noexcept {
    static auto factories = BehaviourIntegratorFactory::buildFactories();
    const auto p = factories.find(h);
    if (p == factories.end()) {
      return ctx.registerErrorMessage(
          "BehaviourIntegratorFactory::get: unsupported hypothesis '" +
          std::string(mgis::behaviour::toString(h)) + "'");
    }
    return p->second.get();
  }  // end of BehaviourIntegratorFactory::get

  BehaviourIntegratorFactory& BehaviourIntegratorFactory::get(
      const Hypothesis h) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    return BehaviourIntegratorFactory::get(ctx, h) | or_raise;
  }  // end of BehaviourIntegratorFactory::get

  bool BehaviourIntegratorFactory::addGenerator(Context& ctx,
                                                const std::string& n,
                                                const Generator g) noexcept {
    if (this->generators.count(n) != 0) {
      return ctx.registerErrorMessage(
          "BehaviourIntegratorFactory::addGenerator: "
          "a generator named '" +
          n + "' has already been declared");
    }
    if (!g) {
      return ctx.registerErrorMessage(
          "BehaviourIntegratorFactory::addGenerator: "
          "invalid generator provided for behaviour integrator '" +
          n + "'");
    }
    this->generators.insert({n, g});
    return true;
  }  // end of addGenerator

  void BehaviourIntegratorFactory::addGenerator(attributes::MayAbort,
                                                std::string_view n,
                                                const Generator g) {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    this->addGenerator(ctx, std::string{n}, g) | or_die;
  }  // end of addGenerator

  void BehaviourIntegratorFactory::addGenerator(
      attributes::MayAbort,
      std::string_view n,
      const DeprecatedGeneratorType g) {
    auto ng = [g](Context& nctx, const FiniteElementDiscretization& nfed,
                  const size_type nm, std::unique_ptr<const Behaviour> nb,
                  const Parameters& nparams)
        -> std::unique_ptr<AbstractBehaviourIntegrator> {
      if (!nparams.empty()) {
        return nctx.registerErrorMessage("no parameter expected");
      }
      try {
        return g(nfed, nm, std::move(nb));
      } catch (...) {
        std::ignore = registerExceptionInErrorBacktrace(nctx);
      }
      return {};
    };
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    this->addGenerator(ctx, std::string{n}, ng) | or_die;
  }  // end of addGenerator

  std::unique_ptr<AbstractBehaviourIntegrator>
  BehaviourIntegratorFactory::generate(
      Context& ctx,
      std::string_view n,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b,
      const Parameters& params) const noexcept {
    const auto p = this->generators.find(n);
    if (p == this->generators.end()) {
      return ctx.registerErrorMessage(
          "BehaviourIntegratorFactory::generate: "
          "no generator named '" +
          std::string{n} + "' declared");
    }
    const auto& g = p->second;
    try {
      auto bi = g(ctx, fed, m, std::move(b), params);
      if (isInvalid(bi)) {
        return ctx.registerErrorMessage(
            "BehaviourIntegratorFactory::generate: "
            "generation of behaviour integrator '" +
            std::string{n} + "' failed");
      }
      return bi;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
    }
    return {};
  }  // end of BehaviourIntegratorFactory::generate

  std::unique_ptr<AbstractBehaviourIntegrator>
  BehaviourIntegratorFactory::generate(
      std::string_view n,
      const FiniteElementDiscretization& fed,
      const size_type m,
      std::unique_ptr<const Behaviour> b) const {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    return this->generate(ctx, n, fed, m, std::move(b), {}) | or_raise;
  }  // end of BehaviourIntegratorFactory::generate

  BehaviourIntegratorFactory::BehaviourIntegratorFactory() = default;
  BehaviourIntegratorFactory::BehaviourIntegratorFactory(
      BehaviourIntegratorFactory&&) = default;
  BehaviourIntegratorFactory::~BehaviourIntegratorFactory() noexcept = default;

}  // end of namespace mfem_mgis
