/*!
 * \file   src/UniformHeatSourceBoundaryCondition.cxx
 * \brief  This file implements the `UniformHeatSourceBoundaryCondition` class
 * \author Thomas Helfer
 * \date   27/09/2024
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <iterator>
#include <iostream>

#include <algorithm>
#include "mfem/fem/linearform.hpp"
#include "mfem/fem/nonlinearform.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/plinearform.hpp"
#include "mfem/fem/pnonlinearform.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/fem/nonlininteg.hpp"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformHeatSourceBoundaryCondition.hxx"

namespace mfem_mgis {

  //! \brief base class of the form integrators imposing a uniform heat source
  struct UniformHeatSourceBoundaryCondition::
      UniformHeatSourceFormIntegratorBase {
    //! \brief constructor
    UniformHeatSourceFormIntegratorBase()
        : heat_source(0) {}  // end of UniformHeatSourceFormIntegratorBase
    void setHeatSource(const real pr) { this->heat_source = pr; }
    /*!
     * \brief set the axisymmetrical hypothesis
     * \param[in] b: if true, the domain is a solid of revolution whose axis
     * is the z axis: the heat source is weighted by the circumference of the
     * circle described by the integration points
     */
    void setAxisymmetricalHypothesis(const bool b) { this->axisymmetrical = b; }
    //! \brief destructor
    virtual ~UniformHeatSourceFormIntegratorBase() = default;

   protected:
    //
    [[nodiscard]] virtual const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept = 0;
    //
    void computeResidual(mfem::Vector &R,
                         const mfem::FiniteElement &e,
                         mfem::ElementTransformation &tr) {
      const int nnodes = e.GetDof();
#ifdef MFEM_THREAD_SAFE
      mfem::Vector shape;
#endif
      //
      shape.SetSize(nnodes);
      // initialize the residual
      R.SetSize(nnodes);
      R = 0.0;
      // selection of the integration rule
      const auto *ir = this->getIntegrationRule(e);
      // loop over the integration point
      for (int i = 0; i < ir->GetNPoints(); i++) {
        const auto &ip = ir->IntPoint(i);
        tr.SetIntPoint(&ip);
        // computation of the external forces
        e.CalcShape(ip, shape);
        auto w = ip.weight * tr.Weight();
        if (this->axisymmetrical) {
          // the domain is a solid of revolution whose axis is the z axis:
          // the volume measure is \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S
          // \f$, where \f$ r \f$ is the radius of the integration point,
          // i.e. the first coordinate of its physical position
          w *= getCircumference(getRadius(tr, ip));
        }
        for (int ni = 0; ni != nnodes; ++ni) {
          R[ni] += w * (this->heat_source) * shape[ni];
        }
      }
    }  // end of computeResidual

    real heat_source;
    //! \brief if the axisymmetrical hypothesis holds, see
    //! `setAxisymmetricalHypothesis`
    bool axisymmetrical = false;

#ifndef MFEM_THREAD_SAFE
   private:
    //! \brief vector used to store the value of the shape functions
    mfem::Vector shape;
#endif
  };

  //! \brief linear form implementing a uniform imposed heat source
  struct UniformHeatSourceBoundaryCondition::
      UniformHeatSourceLinearFormIntegrator final
      : public LinearFormIntegrator,
        public UniformHeatSourceBoundaryCondition::
            UniformHeatSourceFormIntegratorBase {
    //! \brief constructor
    UniformHeatSourceLinearFormIntegrator() {
    }  // end of UniformHeatSourceLinearFormIntegrator
    // MFEM API
    void AssembleRHSElementVect(const mfem::FiniteElement &e,
                                mfem::ElementTransformation &tr,
                                mfem::Vector &R) override {
      this->computeResidual(R, e, tr);
    }  // end of AssembleElementVector
    //! \brief destructor
    ~UniformHeatSourceLinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        // Under the axisymmetrical hypothesis, the integrand involves the
        // radius of the integration point, whose polynomial degree is the
        // one of the element transformation. The integrand is integrated
        // exactly if this degree does not exceed the one of the finite element
        const auto o =
            this->axisymmetrical ? 4 * e.GetOrder() : 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule
  };   // end of UniformHeatSourceLinearFormIntegrator

  //! \brief nonlinear form implementing a uniform imposed heat source
  struct UniformHeatSourceBoundaryCondition::
      UniformHeatSourceNonlinearFormIntegrator final
      : public NonlinearFormIntegrator,
        public UniformHeatSourceBoundaryCondition::
            UniformHeatSourceFormIntegratorBase {
    //! \brief constructor
    UniformHeatSourceNonlinearFormIntegrator() {
    }  // end of UniformHeatSourceNonlinearFormIntegrator
    // MFEM API
    void AssembleElementVector(const mfem::FiniteElement &e,
                               mfem::ElementTransformation &tr,
                               const mfem::Vector &,
                               mfem::Vector &R) override {
      this->computeResidual(R, e, tr);
    }  // end of AssembleElementVector

    void AssembleElementGrad(const mfem::FiniteElement &e,
                             mfem::ElementTransformation &,
                             const mfem::Vector &,
                             mfem::DenseMatrix &K) override {
      const int nnodes = e.GetDof();
      K.SetSize(nnodes, nnodes);
      K = 0.0;
    }
    //! \brief destructor
    ~UniformHeatSourceNonlinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        // Under the axisymmetrical hypothesis, the integrand involves the
        // radius of the integration point, whose polynomial degree is the
        // one of the element transformation. The integrand is integrated
        // exactly if this degree does not exceed the one of the finite element
        const auto o =
            this->axisymmetrical ? 4 * e.GetOrder() : 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule
  };   // end of UniformHeatSourceNonlinearFormIntegrator

  UniformHeatSourceBoundaryCondition::UniformHeatSourceBoundaryCondition(
      Context& ctx,
      AbstractNonLinearEvolutionProblem &p,
      const Parameters &params)
      : finiteElementDiscretization(p.getFiniteElementDiscretization()),
        mids(getMaterialsIdentifiers(throwing, p, params, false)),
        loading_evolution(ctx, p, params, "LoadingEvolution"),
        nfi(new UniformHeatSourceNonlinearFormIntegrator) {
    this->axisymmetrical = isAxisymmetrical(p.getHypothesis());
    this->nfi->setAxisymmetricalHypothesis(this->axisymmetrical);
  }  // end of UniformHeatSourceBoundaryCondition

  UniformHeatSourceBoundaryCondition::UniformHeatSourceBoundaryCondition(
      const FiniteElementDiscretization &fed,
      const size_type mid,
      std::function<real(const real)> prvalues)
      : finiteElementDiscretization(fed),
        mids(1, mid),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(prvalues))),
        nfi(new UniformHeatSourceNonlinearFormIntegrator) {}

  UniformHeatSourceBoundaryCondition::UniformHeatSourceBoundaryCondition(
      const FiniteElementDiscretization &fed,
      const std::string_view mid,
      std::function<real(const real)> prvalues)
      : finiteElementDiscretization(fed),
        mids(getMaterialsIdentifiers(throwing, fed, mid)),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(prvalues))),
        nfi(new UniformHeatSourceNonlinearFormIntegrator) {}

  OptionalReference<const LoadingEvolutionManager>
  UniformHeatSourceBoundaryCondition::getLoadingEvolutionManager()
      const noexcept {
    return this->loading_evolution.getLoadingEvolutionManager();
  }  // end of getLoadingEvolutionManager

  bool UniformHeatSourceBoundaryCondition::checkCompatibility(
      const Hypothesis h) const noexcept {
    return this->axisymmetrical == isAxisymmetrical(h);
  }  // end of checkCompatibility

  bool UniformHeatSourceBoundaryCondition::setup(Context &ctx,
                                                 const real t,
                                                 const real dt) noexcept {
    // The loading evolution may not be able to provide a value: the errors
    // are reported through the context by the handle and by the loading
    // evolution itself
    auto success = true;
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      success = false;
    } else {
      const auto heat_source = (*evolution)->getValue(ctx, t + dt);
      if (isInvalid(heat_source)) {
        success = false;
      } else {
        this->nfi->setHeatSource(*heat_source);
      }
    }
    return isTrueOnAllProcesses(this->finiteElementDiscretization, success);
  }  // end of setup

#ifdef MFEM_USE_MPI
  bool UniformHeatSourceBoundaryCondition::addNonlinearFormIntegrator(
      Context &, NonlinearForm<true> &f, const mfem::Vector &) noexcept {
    auto &m = this->finiteElementDiscretization.getMesh<true>();
    this->materials_markers =
        mfem::Array<mfem_mgis::size_type>(m.attributes.Max());
    this->materials_markers = 0;
    for (const auto &mid : mids) {
      this->materials_markers[mid - 1] = 1;
    }
    f.AddDomainIntegrator(this->nfi, this->materials_markers);
    this->shallFreeIntegrator = false;
    return true;
  }    // end of addNonlinearFormIntegrator
#endif /* MFEM_USE_MPI */

  bool UniformHeatSourceBoundaryCondition::addNonlinearFormIntegrator(
      Context &, NonlinearForm<false> &f, const mfem::Vector &) noexcept {
    auto &m = this->finiteElementDiscretization.getMesh<false>();
    this->materials_markers =
        mfem::Array<mfem_mgis::size_type>(m.attributes.Max());
    this->materials_markers = 0;
    for (const auto &mid : mids) {
      this->materials_markers[mid - 1] = 1;
    }
    f.AddDomainIntegrator(this->nfi, this->materials_markers);
    this->shallFreeIntegrator = false;
    return true;
  }  // end of addNonlinearFormIntegrator

#ifdef MFEM_USE_MPI
  bool UniformHeatSourceBoundaryCondition::addLinearFormIntegrators(
      Context &ctx,
      BilinearForm<true> &,
      LinearForm<true> &b,
      const mfem::Vector &,
      const real t,
      const real dt) noexcept {
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto heat_source = (*evolution)->getValue(ctx, t + dt);
    if (isInvalid(heat_source)) {
      return false;
    }
    auto &m = this->finiteElementDiscretization.getMesh<true>();
    this->materials_markers =
        mfem::Array<mfem_mgis::size_type>(m.attributes.Max());
    this->materials_markers = 0;
    for (const auto &mid : mids) {
      this->materials_markers[mid - 1] = 1;
    }
    auto *form = new UniformHeatSourceLinearFormIntegrator();
    form->setHeatSource(*heat_source);
    form->setAxisymmetricalHypothesis(this->axisymmetrical);
    b.AddDomainIntegrator(form, this->materials_markers);
    return true;
  }    // end of addLinearFormIntegrators
#endif /* MFEM_USE_MPI */

  bool UniformHeatSourceBoundaryCondition::addLinearFormIntegrators(
      Context &ctx,
      BilinearForm<false> &,
      LinearForm<false> &b,
      const mfem::Vector &,
      const real t,
      const real dt) noexcept {
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto heat_source = (*evolution)->getValue(ctx, t + dt);
    if (isInvalid(heat_source)) {
      return false;
    }
    auto &m = this->finiteElementDiscretization.getMesh<false>();
    this->materials_markers =
        mfem::Array<mfem_mgis::size_type>(m.attributes.Max());
    this->materials_markers = 0;
    for (const auto &mid : mids) {
      this->materials_markers[mid - 1] = 1;
    }
    auto *form = new UniformHeatSourceLinearFormIntegrator();
    form->setHeatSource(*heat_source);
    form->setAxisymmetricalHypothesis(this->axisymmetrical);
    b.AddDomainIntegrator(form, this->materials_markers);
    return true;
  }  // end of addLinearFormIntegrators

  UniformHeatSourceBoundaryCondition::~UniformHeatSourceBoundaryCondition() {
    if (this->shallFreeIntegrator) {
      delete this->nfi;
    }
  }

}  // end of namespace mfem_mgis
