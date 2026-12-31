/*!
 * \file   src/BehaviourIntegratorBase.cxx
 * \brief  This file implements the `BehaviourIntegratorBase` class
 * \author Thomas Helfer
 * \date   13/10/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MGIS/Behaviour/Integrate.hxx"
#include "MGIS/Behaviour/BehaviourDataView.hxx"
#include "MGIS/Behaviour/Variable.hxx"
#include "mfem/linalg/operator.hpp"
#include "mfem/fem/eltrans.hpp"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/QPEvaluator/AbstractQPEvaluator.hxx"
#include "MFEMMGIS/BehaviourIntegratorBase.hxx"

namespace mfem_mgis {

  [[nodiscard]] static std::string prependBehaviourDescriptionToErrorMessage(
      const Behaviour& b, const std::string& e) {
    return "error while treating behaviour '" + b.behaviour +
           "' implemented by '" + b.function + "' in library '" + b.library +
           "': " + e;
  }  // end of prependBehaviourDescriptionToErrorMessage

  //! \return a textual representation of a list of sizes
  [[nodiscard]] static std::string convertSizesToString(
      const std::vector<size_type>& sizes) {
    auto r = std::string{};
    for (const auto s : sizes) {
      r += r.empty() ? "" : ", ";
      r += std::to_string(s);
    }
    return "(" + r + ")";
  }  // end of convertSizesToString

  //! \return a textual representation of a list of sizes of tangent blocks
  [[nodiscard]] static std::string convertSizesOfTangentOperatorBlocksToString(
      const std::vector<std::pair<size_type, size_type>>& sizes) {
    auto r = std::string{};
    for (const auto& [s1, s2] : sizes) {
      r += r.empty() ? "" : ", ";
      r += std::to_string(s1) + "x" + std::to_string(s2);
    }
    return "(" + r + ")";
  }  // end of convertSizesOfTangentOperatorBlocksToString

  BehaviourIntegratorBase::BehaviourIntegratorBase(
      const PartialQuadratureSpace& s, std::unique_ptr<const Behaviour> b_ptr)
      : Material(s, std::move(b_ptr)) {
    // the weights used by the projections are the ones of the quadrature space
    if (isAxisymmetrical(this->b.hypothesis) != isAxisymmetrical(s)) {
      const auto h = s.getHypothesis();
      raise(prependBehaviourDescriptionToErrorMessage(
          this->b,
          "the modelling hypothesis of the behaviour (" +
              std::string(mgis::behaviour::toString(this->b.hypothesis)) +
              ") is not consistent with the one of the partial quadrature "
              "space (" +
              (isValid(h) ? std::string(mgis::behaviour::toString(*h))
                          : std::string("undefined")) +
              "): it must be given to the constructor of the partial "
              "quadrature space"));
    }
    // The following arrays are storing material properties and external
    // state variables. They can be allocated a single time
    this->wks.mps.resize(getArraySize(this->b.mps, this->b.hypothesis));
    this->wks.esvs0.resize(getArraySize(this->b.esvs, this->b.hypothesis));
    this->wks.esvs1.resize(getArraySize(this->b.esvs, this->b.hypothesis));
  }  // end of BehaviourIntegratorBase

  real BehaviourIntegratorBase::getIntegrationPointWeight(
      mfem::ElementTransformation& tr,
      const mfem::IntegrationPoint& ip) const noexcept {
    if (isAxisymmetrical(this->b.hypothesis)) {
      // The domain of definition of the behaviour is a solid of revolution
      // whose axis is the z axis: the volume measure is
      // \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S \f$, where \f$ r \f$ is the
      // radius of the integration point, i.e. the first coordinate of its
      // physical position
      return getCircumference(getRadius(tr, ip)) * ip.weight * tr.Weight();
    }
    return ip.weight * tr.Weight();
  }  // end of BehaviourIntegratorBase::getIntegrationPointWeight

  void BehaviourIntegratorBase::checkHypothesis(attributes::Throwing,
                                                const Hypothesis h) const {
    using namespace mgis::behaviour;
    if (this->b.hypothesis != h) {
      const auto h1 = std::string(toString(this->b.hypothesis));
      const auto h2 = std::string(toString(h));
      raise(prependBehaviourDescriptionToErrorMessage(
          this->b, "the behaviour hypothesis (" + h1 + ") does not match the " +
                       "integrator hypothesis (" + h2 + ")"));
    }
  }  // end of BehaviourIntegratorBase::checkHypothesis

  void BehaviourIntegratorBase::checkIfAFiniteStrainBehaviourIsDeclared(
      attributes::Throwing) const {
    auto isDeformationGradient = [](const mgis::behaviour::Variable& g) {
      if (g.name != "DeformationGradient") {
        return false;
      }
      if (g.type != mgis::behaviour::Variable::TENSOR) {
        return false;
      }
      return true;
    };
    auto isPK1 = [](const mgis::behaviour::Variable& g) {
      if (g.name != "FirstPiolaKirchhoffStress") {
        return false;
      }
      if (g.type != mgis::behaviour::Variable::TENSOR) {
        return false;
      }
      return true;
    };
    if ((this->b.btype != Behaviour::STANDARDFINITESTRAINBEHAVIOUR) &&
        (this->b.btype != Behaviour::GENERALBEHAVIOUR)) {
      this->throwInvalidBehaviourType(
          throwing,
          "expected a finite strain behaviour or a general behaviour");
    }
    if (this->b.btype == Behaviour::STANDARDFINITESTRAINBEHAVIOUR) {
      if (this->b.kinematic != Behaviour::FINITESTRAINKINEMATIC_F_CAUCHY) {
        this->throwInvalidBehaviourKinematic(
            throwing, "expected a standard finite strain behaviour kinematic");
      }
    }
    if ((this->b.gradients.size() != 1) ||
        (!isDeformationGradient(this->b.gradients.at(0)))) {
      this->throwInvalidBehaviourType(
          throwing,
          "expected a finite strain behaviour or a general behaviour whose "
          "only gradient is the deformation gradient, a non symmetric "
          "tensor");
    }
    if ((this->b.thermodynamic_forces.size() != 1) ||
        (!isPK1(this->b.thermodynamic_forces.at(0)))) {
      this->throwInvalidBehaviourType(
          throwing,
          "expected a finite strain behaviour or a general behaviour whose "
          "only thermodynamic force is the first Piola-Kirchhoff stress, a non "
          "symmetric tensor");
    }
    if ((this->b.to_blocks.size() != 1) ||
        (!isPK1(this->b.to_blocks.at(0).first)) ||
        (!isDeformationGradient(this->b.to_blocks.at(0).second))) {
      this->throwInvalidBehaviourType(
          throwing,
          "expected a finite strain behaviour or a general behaviour whose "
          "only tangent operator block is the derivative of the first "
          "Piola-Kirchhoff stress with respect to the deformation gradient, "
          "both being non symmetric tensors");
    }
  }  // end of checkIfAFiniteStrainBehaviourIsDeclared

  void BehaviourIntegratorBase::checkBehaviourVariablesSizes(
      attributes::Throwing,
      const CheckBehaviourVariablesSizesArguments& args) const {
    const auto h = this->b.hypothesis;
    auto get_size = [h](const mgis::behaviour::Variable& v) {
      return static_cast<size_type>(getVariableSize(v, h));
    };
    auto gsizes = std::vector<size_type>{};
    for (const auto& g : this->b.gradients) {
      gsizes.push_back(get_size(g));
    }
    if (gsizes != args.gradients_sizes) {
      this->throwInvalidBehaviourType(
          throwing, "the sizes of the gradients " +
                        convertSizesToString(gsizes) +
                        " do not match the expected ones " +
                        convertSizesToString(args.gradients_sizes));
    }
    auto fsizes = std::vector<size_type>{};
    for (const auto& f : this->b.thermodynamic_forces) {
      fsizes.push_back(get_size(f));
    }
    if (fsizes != args.thermodynamic_forces_sizes) {
      this->throwInvalidBehaviourType(
          throwing, "the sizes of the thermodynamic forces " +
                        convertSizesToString(fsizes) +
                        " do not match the expected ones " +
                        convertSizesToString(args.thermodynamic_forces_sizes));
    }
    auto bsizes = std::vector<std::pair<size_type, size_type>>{};
    for (const auto& [v1, v2] : this->b.to_blocks) {
      bsizes.emplace_back(get_size(v1), get_size(v2));
    }
    if (bsizes != args.tangent_operator_blocks_sizes) {
      this->throwInvalidBehaviourType(
          throwing, "the sizes of the tangent operator blocks " +
                        convertSizesOfTangentOperatorBlocksToString(bsizes) +
                        " do not match the expected ones " +
                        convertSizesOfTangentOperatorBlocksToString(
                            args.tangent_operator_blocks_sizes));
    }
  }  // end of checkBehaviourVariablesSizes

  void BehaviourIntegratorBase::checkBehaviourSymmetry(
      attributes::Throwing, const Behaviour::Symmetry s) const {
    if (this->b.symmetry != s) {
      if (s == Behaviour::ORTHOTROPIC) {
        this->throwInvalidBehaviourSymmetry(
            throwing, "expected an orthotropic behaviour");
      } else {
        this->throwInvalidBehaviourSymmetry(  //
            throwing, "expected an isotropic behaviour");
      }
    }
  }  // end of checkBehaviourSymmetry

  void BehaviourIntegratorBase::throwInvalidBehaviourType(
      attributes::Throwing, const std::string& e) const {
    auto msg = std::string{"invalid behaviour type"};
    if (!e.empty()) {
      msg += ", " + e;
    }
    raise(prependBehaviourDescriptionToErrorMessage(this->b, msg));
  }  // end of throwInvalidBehaviourType

  void BehaviourIntegratorBase::throwInvalidBehaviourSymmetry(
      attributes::Throwing, const std::string& e) const {
    auto msg = std::string{"invalid behaviour symmetry"};
    if (!e.empty()) {
      msg += ", " + e;
    }
    raise(prependBehaviourDescriptionToErrorMessage(this->b, msg));
  }  // end of throwInvalidBehaviourSymmetry

  void BehaviourIntegratorBase::throwInvalidBehaviourKinematic(
      attributes::Throwing, const std::string& e) const {
    auto msg = std::string{"invalid behaviour kinematic"};
    if (!e.empty()) {
      msg += ", " + e;
    }
    raise(prependBehaviourDescriptionToErrorMessage(this->b, msg));
  }  // end of throwInvalidBehaviourKinematic

  static bool checkQuadratureFunctionEvaluator(
      Context& ctx,
      const AbstractBehaviourIntegrator& b,
      const AbstractQPEvaluator& e) {
    const auto& bqspace = b.getPartialQuadratureSpace();
    const auto& eqspace = e.getPartialQuadratureSpace();
    const auto& mesh = bqspace.getMeshDiscretization();
    if (mesh != eqspace.getMeshDiscretization()) {
      return ctx.registerErrorMessage(
          "partial quadrature evaluator is not defined on the mesh of the "
          "behaviour integrator");
    }
    if (bqspace.getLocation() != eqspace.getLocation()) {
      return ctx.registerErrorMessage(
          "partial quadrature evaluator is not defined on the location of the "
          "behaviour integrator");
    }
    if (bqspace == eqspace) {
      return true;
    }
    const auto& fed = bqspace.getFiniteElementDiscretization();
    const auto& fespaces_manager = fed.getFiniteElementSpacesManager();
    // the values of the evaluator are passed as is to the behaviour
    // integrator, so both spaces must have the same quadrature points
    const auto check_quadrature_points = [&ctx, &bqspace, &eqspace]() -> bool {
      const auto oeq = areMappable(ctx, bqspace, eqspace);
      if (isInvalid(oeq)) {
        return false;
      }
      if (!(*oeq)) {
        return ctx.registerErrorMessage("unmatched quadrature points");
      }
      return true;
    };
    if (mesh.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      const auto ofes = eqspace.getFiniteElementSpace<true>(ctx);
      if (isInvalid(ofes)) {
        return false;
      }
      if (!(fespaces_manager.manages(*ofes))) {
        return ctx.registerErrorMessage("unmatched finite element spaces");
      }
      const auto omb = bqspace.getMesh<true>(ctx);
      const auto ome = eqspace.getMesh<true>(ctx);
      if (!areValid(omb, ome)) {
        return false;
      }
      if (&(*omb) != &(*ome)) {
        return ctx.registerErrorMessage("unmatched meshes");
      }
      return check_quadrature_points();
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    const auto ofes = eqspace.getFiniteElementSpace<false>(ctx);
    if (isInvalid(ofes)) {
      return false;
    }
    if (!(fespaces_manager.manages(*ofes))) {
      return ctx.registerErrorMessage("unmatched finite element spaces");
    }
    const auto omb = bqspace.getMesh<false>(ctx);
    const auto ome = eqspace.getMesh<false>(ctx);
    if (!areValid(omb, ome)) {
      return false;
    }
    if (&(*omb) != &(*ome)) {
      return ctx.registerErrorMessage("unmatched meshes");
    }
    return check_quadrature_points();
  }  // end of checkQuadratureFunctionEvaluator

  bool BehaviourIntegratorBase::setMaterialProperty(
      Context& ctx,
      std::string_view name,
      std::shared_ptr<const AbstractQPEvaluator> e,
      const TimeStepStage ts) noexcept {
    const auto omp = getVariable(ctx, this->b.mps, name);
    if (isInvalid(omp)) {
      return false;
    }
    if (e.get() == nullptr) {
      return ctx.registerErrorMessage(
          "invalid partial quadrature function evaluator given for material "
          "property '" +
          omp->name + "'");
    }
    if (!checkQuadratureFunctionEvaluator(ctx, *this, *e)) {
      return false;
    }
    if (omp->type != mgis::behaviour::Variable::SCALAR) {
      return ctx.registerErrorMessage(
          "invalid material property '" + omp->name +
          "' (only scalar material properties are supported)");
    }
    if (e->getNumberOfComponents() != 1) {
      return ctx.registerErrorMessage(
          "invalid number of components for partial quadrature function "
          "evaluator given for material property '" +
          omp->name + "' (" + std::to_string(e->getNumberOfComponents()) +
          ", expected 1)");
    }
    if (ts == TimeStepStage::BEGINNING_OF_TIME_STEP) {
      if (!unsetMaterialProperty(ctx, this->s0, name)) {
        return false;
      }
      this->material_properties_evaluators_bts.insert_or_assign(
          std::string{name}, e);
    } else {
      if (!unsetMaterialProperty(ctx, this->s1, name)) {
        return false;
      }
      this->material_properties_evaluators_ets.insert_or_assign(
          std::string{name}, e);
    }
    return true;
  }  // end of setMaterialProperty

  bool BehaviourIntegratorBase::setExternalStateVariable(
      Context& ctx,
      std::string_view name,
      std::shared_ptr<const AbstractQPEvaluator> e,
      const TimeStepStage ts) noexcept {
    const auto oesv = getVariable(ctx, this->b.esvs, name);
    if (isInvalid(oesv)) {
      return false;
    }
    if (e.get() == nullptr) {
      return ctx.registerErrorMessage(
          "invalid partial quadrature function evaluator given for external "
          "state variable '" +
          oesv->name + "'");
    }
    if (!checkQuadratureFunctionEvaluator(ctx, *this, *e)) {
      return false;
    }
    const auto osize = getVariableSize(ctx, *oesv, this->b.hypothesis);
    if (isInvalid(osize)) {
      return false;
    }
    if (e->getNumberOfComponents() != *osize) {
      return ctx.registerErrorMessage(
          "invalid number of components for partial quadrature function "
          "evaluator given for external state variable '" +
          oesv->name + "' (" + std::to_string(e->getNumberOfComponents()) +
          ", expected " + std::to_string(*osize) + ")");
    }
    if (ts == TimeStepStage::BEGINNING_OF_TIME_STEP) {
      if (!unsetExternalStateVariable(ctx, this->s0, name)) {
        return false;
      }
      this->external_state_variables_evaluators_bts.insert_or_assign(
          std::string{name}, e);
    } else {
      if (!unsetExternalStateVariable(ctx, this->s1, name)) {
        return false;
      }
      this->external_state_variables_evaluators_ets.insert_or_assign(
          std::string{name}, e);
    }
    return true;
  }  // end of setExternalStateVariable

  const PartialQuadratureSpace&
  BehaviourIntegratorBase::getPartialQuadratureSpace() const noexcept {
    return static_cast<const Material*>(this)->getPartialQuadratureSpace();
  }  // end of getPartialQuadratureSpace

  real BehaviourIntegratorBase::getTimeIncrement() const noexcept {
    return this->time_increment;
  }  // end of getTimeIncrement

  void BehaviourIntegratorBase::setTimeIncrement(const real dt) {
    this->time_increment = dt;
  }  // end of setTimeIncrement

  bool BehaviourIntegratorBase::hasMaterial() const noexcept { return true; }

  OptionalReference<Material> BehaviourIntegratorBase::getMaterial(
      Context&) noexcept {
    return OptionalReference<Material>{this};
  }  // end of getMaterial

  OptionalReference<const Material> BehaviourIntegratorBase::getMaterial(
      Context&) const noexcept {
    return OptionalReference<const Material>{this};
  }  // end of getMaterial

  bool BehaviourIntegratorBase::setup(Context& ctx,
                                      const real t,
                                      const real dt) noexcept {
    // note: synchronization among MPI processes is done later
    // in the calling nonlinear evolution problem
    if ((this->b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) &&
        (std::holds_alternative<std::monostate>(this->r2D)) &&
        (std::holds_alternative<std::monostate>(this->r3D))) {
      // the integration of the behaviour would throw
      return ctx.registerErrorMessage(
          "the rotation matrix required by the orthotropic behaviour '" +
          this->b.behaviour + "' is not set");
    }
    this->wks.pqfcts_mps_bts.clear();
    this->wks.pqfcts_mps_ets.clear();
    this->wks.pqfcts_esvs_bts.clear();
    this->wks.pqfcts_esvs_ets.clear();
    for (const auto& [name, e] : this->material_properties_evaluators_bts) {
      if (e->isUniform()) {
        const auto ovalue = e->getUniformValue(ctx, t, dt);
        if (isInvalid(ovalue)) {
          return false;
        }
        if (std::holds_alternative<real>(*ovalue)) {
          if (!mgis::behaviour::setMaterialProperty(
                  ctx, this->s0, name, std::get<real>(*ovalue),
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        } else {
          if (!mgis::behaviour::setMaterialProperty(
                  ctx, this->s0, name, std::get<std::vector<real>>(*ovalue),
                  mgis::behaviour::MaterialStateManager::LOCAL_STORAGE,
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        }
      } else {
        auto of = evaluate(ctx, *e, t, dt, {.ensure_contiguous_storage = true});
        if (isInvalid(of)) {
          return false;
        }
        if (this->wks.pqfcts_mps_bts.contains(name)) {
          this->wks.pqfcts_mps_bts.erase(name);
        }
        this->wks.pqfcts_mps_bts.insert({name, std::move(*of)});
      }
    }
    for (const auto& [name, e] : this->material_properties_evaluators_ets) {
      if (e->isUniform()) {
        const auto ovalue = e->getUniformValue(ctx, t, dt);
        if (isInvalid(ovalue)) {
          return false;
        }
        if (std::holds_alternative<real>(*ovalue)) {
          if (!mgis::behaviour::setMaterialProperty(
                  ctx, this->s1, name, std::get<real>(*ovalue),
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        } else {
          if (!mgis::behaviour::setMaterialProperty(
                  ctx, this->s1, name, std::get<std::vector<real>>(*ovalue),
                  mgis::behaviour::MaterialStateManager::LOCAL_STORAGE,
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        }
      } else {
        auto of = evaluate(ctx, *e, t, dt, {.ensure_contiguous_storage = true});
        if (isInvalid(of)) {
          return false;
        }
        if (this->wks.pqfcts_mps_ets.contains(name)) {
          this->wks.pqfcts_mps_ets.erase(name);
        }
        this->wks.pqfcts_mps_ets.insert({name, std::move(*of)});
      }
    }
    for (const auto& [name, e] :
         this->external_state_variables_evaluators_bts) {
      if (e->isUniform()) {
        const auto ovalue = e->getUniformValue(ctx, t, dt);
        if (isInvalid(ovalue)) {
          return false;
        }
        if (std::holds_alternative<real>(*ovalue)) {
          if (!mgis::behaviour::setExternalStateVariable(
                  ctx, this->s0, name, std::get<real>(*ovalue),
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        } else {
          if (!mgis::behaviour::setExternalStateVariable(
                  ctx, this->s0, name, std::get<std::vector<real>>(*ovalue),
                  mgis::behaviour::MaterialStateManager::LOCAL_STORAGE,
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        }
      } else {
        auto of = evaluate(ctx, *e, t, dt, {.ensure_contiguous_storage = true});
        if (isInvalid(of)) {
          return false;
        }
        if (this->wks.pqfcts_esvs_bts.contains(name)) {
          this->wks.pqfcts_esvs_bts.erase(name);
        }
        this->wks.pqfcts_esvs_bts.insert({name, std::move(*of)});
      }
    }
    for (const auto& [name, e] :
         this->external_state_variables_evaluators_ets) {
      if (e->isUniform()) {
        const auto ovalue = e->getUniformValue(ctx, t, dt);
        if (isInvalid(ovalue)) {
          return false;
        }
        if (std::holds_alternative<real>(*ovalue)) {
          if (!mgis::behaviour::setExternalStateVariable(
                  ctx, this->s1, name, std::get<real>(*ovalue),
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        } else {
          if (!mgis::behaviour::setExternalStateVariable(
                  ctx, this->s1, name, std::get<std::vector<real>>(*ovalue),
                  mgis::behaviour::MaterialStateManager::LOCAL_STORAGE,
                  mgis::behaviour::MaterialStateManager::NOUPDATE)) {
            return false;
          }
        }
      } else {
        auto of = evaluate(ctx, *e, t, dt, {.ensure_contiguous_storage = true});
        if (isInvalid(of)) {
          return false;
        }
        if (this->wks.pqfcts_esvs_ets.contains(name)) {
          this->wks.pqfcts_esvs_ets.erase(name);
        }
        this->wks.pqfcts_esvs_ets.insert({name, std::move(*of)});
      }
    }
    //
    for (auto& [name, e] : this->wks.pqfcts_mps_bts) {
      if (!mgis::behaviour::setMaterialProperty(
              ctx, this->s0, name, e.getValues(),
              mgis::behaviour::MaterialStateManager::EXTERNAL_STORAGE,
              mgis::behaviour::MaterialStateManager::NOUPDATE)) {
        return false;
      }
    }
    for (auto& [name, e] : this->wks.pqfcts_mps_ets) {
      if (!mgis::behaviour::setMaterialProperty(
              ctx, this->s1, name, e.getValues(),
              mgis::behaviour::MaterialStateManager::EXTERNAL_STORAGE,
              mgis::behaviour::MaterialStateManager::NOUPDATE)) {
        return false;
      }
    }
    for (auto& [name, e] : this->wks.pqfcts_esvs_bts) {
      if (!mgis::behaviour::setExternalStateVariable(
              ctx, this->s0, name, e.getValues(),
              mgis::behaviour::MaterialStateManager::EXTERNAL_STORAGE,
              mgis::behaviour::MaterialStateManager::NOUPDATE)) {
        return false;
      }
    }
    for (auto& [name, e] : this->wks.pqfcts_esvs_ets) {
      if (!mgis::behaviour::setExternalStateVariable(
              ctx, this->s1, name, e.getValues(),
              mgis::behaviour::MaterialStateManager::EXTERNAL_STORAGE,
              mgis::behaviour::MaterialStateManager::NOUPDATE)) {
        return false;
      }
    }
    /*
     * \brief uniform values are treated immediately. For spatially variable
     * fields, we return the information needed to evaluate them
     */
    // This lambda function builds an *evaluator*. Its role is to fill up
    // the `v` vector
    auto dispatch =
        [this, &ctx](
            std::vector<real>& v,
            const std::map<std::string,
                           mgis::behaviour::MaterialStateManager::FieldHolder,
                           std::less<>>& field_holders,
            const std::vector<mgis::behaviour::Variable>& ds)
        -> std::optional<
            std::vector<std::tuple<size_type, size_type, const real*>>> {
      const auto h = this->b.hypothesis;
      if (v.size() != mgis::behaviour::getArraySize(ds, h)) {
        return ctx.registerErrorMessage("integrate: ill allocated memory");
      }
      // evaluators
      auto evs = std::vector<std::tuple<size_type, size_type, const real*>>{};
      auto i = mgis::size_type{};
      for (const auto& d : ds) {
        const auto vsize = mgis::behaviour::getVariableSize(d, h);
        auto p = field_holders.find(d.name);
        if (p == field_holders.end()) {
          auto msg = std::string{"integrate: no variable named '" + d.name +
                                 "' declared"};
          if (!field_holders.empty()) {
            msg += "\nThe following variables were declared: ";
            for (const auto& vs : field_holders) {
              msg += "\n- " + vs.first;
            }
          } else {
            msg += "\nNo variable declared.";
          }
          return ctx.registerErrorMessage(msg);
        }
        // depending on the type of p->second, we are branching
        // on one of the following procedure:
        if (std::holds_alternative<std::monostate>(p->second)) {
          return ctx.registerErrorMessage(
              "field holder associated with variable '" + d.name +
              "' is not initialized");
        } else if (std::holds_alternative<std::span<const real>>(p->second)) {
          const auto& variable_values =
              std::get<std::span<const real>>(p->second);
          //  here we test if the variable_values is uniform: its size is then
          //  the size of targeted external state variable
          if (variable_values.size() == vsize) {
            std::copy(variable_values.begin(), variable_values.end(),
                      v.begin() + i);
          } else {
            //  here we test if the variable_values is not uniform: its size is
            //  then the size of targeted external state variable multiplied by
            //  the number of integration point.
            if (variable_values.size() != vsize * (this->n)) {
              return ctx.registerErrorMessage(
                  "invalid number of variable values given for variable '" +
                  d.name + "'");
            }
            // if we have a span, we store in evs this span for future use
            evs.push_back(std::make_tuple(i, vsize, variable_values.data()));
          }
        } else {
          using MutableFieldHolder =
              mgis::behaviour::MaterialStateManager::MutableFieldHolder;
          if (!std::holds_alternative<MutableFieldHolder>(p->second)) {
            return ctx.registerErrorMessage(
                "unsupport field holder for variable '" + d.name + "'");
          }
          const auto& field_value =
              std::get<MutableFieldHolder>(p->second).value;
          if (std::holds_alternative<real>(field_value)) {
            if (vsize != 1) {
              return ctx.registerErrorMessage(
                  "invalid number of values given for variable '" + d.name +
                  "'");
            }
            // if uniform field, copy field_value into v[i]
            // `evs` will be untouched.
            v[i] = std::get<real>(field_value);
          } else if (std::holds_alternative<std::span<real>>(field_value)) {
            const auto& variable_values =
                std::get<std::span<real>>(field_value);
            if (variable_values.size() == vsize) {
              std::copy(variable_values.begin(), variable_values.end(),
                        v.begin() + i);
            } else {
              if (variable_values.size() != vsize * (this->n)) {
                return ctx.registerErrorMessage(
                    "invalid number of variable values given for variable '" +
                    d.name + "'");
              }
              // if we have a span, we store in evs this span for future use
              evs.push_back(std::make_tuple(i, vsize, variable_values.data()));
            }
          } else {
            const auto& variable_values =
                std::get<std::vector<real>>(field_value);
            if (variable_values.size() == vsize) {
              std::copy(variable_values.begin(), variable_values.end(),
                        v.begin() + i);
            } else {
              if (variable_values.size() != vsize * (this->n)) {
                return ctx.registerErrorMessage(
                    "invalid number of variable values given for variable '" +
                    d.name + "'");
              }
              // if we have a vector, we store in evs this vector for future
              // use
              evs.push_back(std::make_tuple(i, vsize, variable_values.data()));
            }
          }
        }
        i += vsize;
      }
      return evs;
    };  // end of dispatch
    // The `b` field refers to MGIS MaterialDataManager class, which
    // is an ancestor class of the current BehaviourIntegratorBase class.
    auto oevaluators =
        dispatch(this->wks.mps, this->s1.material_properties, this->b.mps);
    if (isInvalid(oevaluators)) {
      return false;
    }
    this->wks.mps_evaluators = *oevaluators;
    // external state variables at the beginning of the time step
    oevaluators = dispatch(this->wks.esvs0, this->s0.external_state_variables,
                           this->b.esvs);
    if (isInvalid(oevaluators)) {
      return false;
    }
    this->wks.esvs0_evaluators = *oevaluators;
    // external state variables at the end of the time step
    oevaluators = dispatch(this->wks.esvs1, this->s1.external_state_variables,
                           this->b.esvs);
    if (isInvalid(oevaluators)) {
      return false;
    }
    this->wks.esvs1_evaluators = *oevaluators;
    return true;
  }  // end of setup

  bool BehaviourIntegratorBase::performsLocalBehaviourIntegration(
      const size_type ip, const IntegrationType it) {
    char error_msg[512];
    error_msg[0] = '\0';
    const auto g_offset = this->s0.gradients_stride * ip;
    const auto t_offset = this->s0.thermodynamic_forces_stride * ip;
    const auto isvs_offset = this->s0.internal_state_variables_stride * ip;
    // Fill vector `v` with material properties or external state variables.
    // Evaluators are used to deal with both uniform or spatially
    // variable quantities.
    auto eval =
        [](std::vector<real>& v,
           const std::vector<std::tuple<size_type, size_type, const real*>>&
               evs,
           const size_type i) {
          for (const auto& [offset, size, values] : evs) {
            if (size == 1) {
              v[offset] = values[i];
            } else {
              const auto b_ptr = values + i * size;
              const auto e_ptr = values + (i + 1) * size;
              std::copy(b_ptr, e_ptr, v.begin() + offset);
            }
          }
        };  // end of eval
    eval(this->wks.mps, this->wks.mps_evaluators, ip);
    eval(this->wks.esvs0, this->wks.esvs0_evaluators, ip);
    eval(this->wks.esvs1, this->wks.esvs1_evaluators, ip);
    //
    rdt = real{1};
    mgis::behaviour::BehaviourDataView v;
    v.error_message = error_msg;
    v.rdt = &rdt;
    v.dt = this->time_increment;
    v.K = this->K.data() + this->K_stride * ip;
    v.speed_of_sound = nullptr;
    v.s0.gradients = this->s0.gradients.data() + g_offset;
    v.s1.gradients = this->s1.gradients.data() + g_offset;
    v.s0.thermodynamic_forces = this->s0.thermodynamic_forces.data() + t_offset;
    v.s1.thermodynamic_forces = this->s1.thermodynamic_forces.data() + t_offset;
    v.s0.material_properties = this->wks.mps.data();
    v.s1.material_properties = this->wks.mps.data();
    v.s0.internal_state_variables =
        this->s0.internal_state_variables.data() + isvs_offset;
    v.s1.internal_state_variables =
        this->s1.internal_state_variables.data() + isvs_offset;
    if (this->b.computesStoredEnergy) {
      v.s0.stored_energy = this->s0.stored_energies.data() + ip;
      v.s1.stored_energy = this->s1.stored_energies.data() + ip;
    } else {
      v.s0.stored_energy = nullptr;
      v.s1.stored_energy = nullptr;
    }
    if (this->b.computesDissipatedEnergy) {
      v.s0.dissipated_energy = this->s0.dissipated_energies.data() + ip;
      v.s1.dissipated_energy = this->s1.dissipated_energies.data() + ip;
    } else {
      v.s0.dissipated_energy = nullptr;
      v.s1.dissipated_energy = nullptr;
    }
    v.s0.mass_density = nullptr;
    v.s1.mass_density = nullptr;
    v.s0.external_state_variables = this->wks.esvs0.data();
    v.s1.external_state_variables = this->wks.esvs1.data();
    v.K[0] = static_cast<int>(it);
    const auto r = mgis::behaviour::integrate(v, this->b);
    if (!((r == 0) || (r == 1))) {
      std::cerr << "behaviour integration failed: " << error_msg
                << "(exit value: " << r << ")" << std::endl;
    }
    return (r == 0) || (r == 1);
  }  // end of BehaviourIntegratorBase::performsLocalBehaviourIntegration

  bool BehaviourIntegratorBase::cleanup(Context& ctx) noexcept {
    for (const auto& [name, e] : this->material_properties_evaluators_bts) {
      std::ignore = e;
      if (!mgis::behaviour::unsetMaterialProperty(ctx, this->s0, name)) {
        return false;
      }
    }
    for (const auto& [name, e] : this->material_properties_evaluators_ets) {
      std::ignore = e;
      if (!mgis::behaviour::unsetMaterialProperty(ctx, this->s1, name)) {
        return false;
      }
    }
    for (const auto& [name, e] :
         this->external_state_variables_evaluators_bts) {
      std::ignore = e;
      if (!mgis::behaviour::unsetExternalStateVariable(ctx, this->s0, name)) {
        return false;
      }
    }
    for (const auto& [name, e] :
         this->external_state_variables_evaluators_ets) {
      std::ignore = e;
      if (!mgis::behaviour::unsetExternalStateVariable(ctx, this->s1, name)) {
        return false;
      }
    }
    this->wks.pqfcts_mps_bts.clear();
    this->wks.pqfcts_mps_ets.clear();
    this->wks.pqfcts_esvs_bts.clear();
    this->wks.pqfcts_esvs_ets.clear();
    return true;
  }  // end of cleanup

  void BehaviourIntegratorBase::revert() {
    mgis::behaviour::revert(*this);
  }  // end of revert

  void BehaviourIntegratorBase::update() {
    mgis::behaviour::update(*this, {.zero_tangent_operator_blocks = false});
  }  // end of update

  void BehaviourIntegratorBase::setMacroscopicGradients(
      std::span<const real> g) {
    Material::setMacroscopicGradients(g);
  }  // end of setMacroscopicGradients

  bool BehaviourIntegratorBase::requiresCurrentSolutionForResidualAssembly()
      const noexcept {
    return false;
  }  // end of requiresCurrentSolutionForResidualAssembly

  bool BehaviourIntegratorBase::requiresCurrentSolutionForJacobianAssembly()
      const noexcept {
    return false;
  }  // end of requiresCurrentSolutionForJacobianAssembly

  bool BehaviourIntegratorBase::canComputeReferenceElementaryResidualNorm()
      const noexcept {
    return isValid(this->reference_thermodynamic_force_amplitudes);
  }  // end of canComputeReferenceElementaryResidualNorm

  bool BehaviourIntegratorBase::setReferenceThermodynamicForceAmplitudes(
      Context& ctx, const std::map<std::string, real>& amplitudes) noexcept {
    if (amplitudes.empty()) {
      return ctx.registerErrorMessage(
          "at least one reference thermodynamic force amplitude must be "
          "provided");
    }
    for (const auto& [name, amplitude] : amplitudes) {
      if (amplitude <= real{}) {
        return ctx.registerErrorMessage(
            "the reference amplitude of the thermodynamic force '" + name +
            "' must be positive");
      }
      if (!mgis::behaviour::contains(this->b.thermodynamic_forces, name)) {
        return ctx.registerErrorMessage(
            "the behaviour does not declare a thermodynamic force named '" +
            name + "'");
      }
    }
    this->reference_thermodynamic_force_amplitudes = amplitudes;
    return true;
  }  // end of setReferenceThermodynamicForceAmplitudes

  std::optional<real>
  BehaviourIntegratorBase::computeReferenceElementaryResidualNorm(
      Context& ctx,
      const mfem::FiniteElement& e,
      mfem::ElementTransformation& tr) noexcept {
    if (!this->canComputeReferenceElementaryResidualNorm()) {
      std::ignore = ctx.registerErrorMessage(
          "no reference thermodynamic force amplitude has been set");
      return {};
    }
    const auto& ir = this->getIntegrationRule(e, tr);
    const auto& qspace = this->getPartialQuadratureSpace();
    const auto stride =
        static_cast<size_type>(this->s1.thermodynamic_forces_stride);
    const auto eoffset = static_cast<size_type>(qspace.getOffset(tr.ElementNo));
    const auto nq = static_cast<size_type>(ir.GetNPoints());
    const auto& amplitudes = *(this->reference_thermodynamic_force_amplitudes);
    // amplitude associated with each component of the thermodynamic forces
    std::vector<real> component_amplitudes(stride);
    auto offset = size_type{};
    for (const auto& f : this->b.thermodynamic_forces) {
      const auto ofsize =
          mgis::behaviour::getVariableSize(ctx, f, this->b.hypothesis);
      if (isInvalid(ofsize)) {
        std::ignore = ctx.registerErrorMessage(
            "the behaviour integrator is unable to compute the size of the "
            "thermodynamic force '" +
            f.name + "'");
        return {};
      }
      // a thermodynamic force whose reference amplitude has not been provided
      // does not contribute to the reference load families: its components
      // are set to zero
      const auto oamp = amplitudes.find(f.name);
      const auto amplitude = oamp != amplitudes.end() ? oamp->second : real{};
      if (offset + *ofsize > stride) {
        std::ignore = ctx.registerErrorMessage(
            "the sum of the sizes of the thermodynamic forces exceeds the "
            "stride of the thermodynamic forces");
        return {};
      }
      for (auto i = size_type{}; i != *ofsize; ++i) {
        component_amplitudes[offset++] = amplitude;
      }
    }
    if (offset != stride) {
      std::ignore = ctx.registerErrorMessage(
          "the sum of the sizes of the thermodynamic forces does not match "
          "the stride of the thermodynamic forces");
      return {};
    }
    // save the thermodynamic forces at the integration points of the element
    std::vector<real> saved(nq * stride);
    for (auto q = size_type{}; q != nq; ++q) {
      const auto s =
          this->s1.thermodynamic_forces.subspan((eoffset + q) * stride, stride);
      std::copy(s.begin(), s.end(), saved.begin() + q * stride);
    }
    // reference load families: the k-th component of the thermodynamic forces
    // is set to the reference amplitude associated with this component and
    // the others are set to zero
    auto elt_forces = mfem::Vector{};
    auto norm = real{};
    for (auto k = size_type{}; k != stride; ++k) {
      for (auto q = size_type{}; q != nq; ++q) {
        auto s = this->s1.thermodynamic_forces.subspan((eoffset + q) * stride,
                                                       stride);
        for (auto j = size_type{}; j != stride; ++j) {
          s[j] = (k == j) ? component_amplitudes[k] : real{};
        }
      }
      this->computeInnerForces(elt_forces, e, tr);
      norm += std::sqrt(mfem::InnerProduct(elt_forces, elt_forces));
    }
    // restore the thermodynamic forces
    for (auto q = size_type{}; q != nq; ++q) {
      auto s =
          this->s1.thermodynamic_forces.subspan((eoffset + q) * stride, stride);
      std::copy(saved.begin() + q * stride, saved.begin() + (q + 1) * stride,
                s.begin());
    }
    return norm;
  }  // end of BehaviourIntegratorBase::computeReferenceElementaryResidualNorm

  BehaviourIntegratorBase::~BehaviourIntegratorBase() = default;

}  // end of namespace mfem_mgis
