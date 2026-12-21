/*!
 * \file   src/UniformImposedPressureBoundaryCondition.cxx
 * \brief  This file implements the `UniformImposedPressureBoundaryCondition`
 * class
 * \author Thomas Helfer
 * \date   27/09/2024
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
#include "mfem/fem/lininteg.hpp"
#include "mfem/fem/nonlininteg.hpp"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"

namespace mfem_mgis {

  //! \brief base class of the form integrators imposing a uniform pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureFormIntegratorBase {
    //! \brief constructor
    UniformImposedPressureFormIntegratorBase()
        : pressure(0) {}  // end of UniformImposedPressureFormIntegratorBase
    void setPressure(const real pr) { this->pressure = pr; }
    //! \brief destructor
    virtual ~UniformImposedPressureFormIntegratorBase() = default;

   protected:
    //
    [[nodiscard]] virtual const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept = 0;
    //
    void computeResidual(mfem::Vector &R,
                         const mfem::FiniteElement &e,
                         mfem::ElementTransformation &tr) noexcept {
      const int dim = e.GetDim() + 1;
      const int nnodes = e.GetDof();
      mfem::Vector n(dim);
      if (dim == 1) {
        n[0] = 1.0;
      }
#ifdef MFEM_THREAD_SAFE
      mfem::Vector shape;
#endif
      //
      shape.SetSize(nnodes);
      // initialize the residual
      R.SetSize(nnodes * dim);
      R = 0.0;
      // selection of the integration rule
      const auto *ir = this->getIntegrationRule(e);
      // loop over the integration point
      for (int i = 0; i < ir->GetNPoints(); i++) {
        const auto &ip = ir->IntPoint(i);
        tr.SetIntPoint(&ip);
        // computation of the normal
        if (dim > 1) {
          CalcOrtho(tr.Jacobian(), n);
        }
        // computation of the external forces
        e.CalcShape(ip, shape);
        for (int ni = 0; ni != nnodes; ++ni) {
          for (int c = 0; c != dim; ++c) {
            R[ni + c * nnodes] +=
                ip.weight * (this->pressure) * n[c] * shape[ni];
          }
        }
      }
    }

    real pressure;

#ifndef MFEM_THREAD_SAFE
   private:
    //! \brief vector used to store the value of the shape functions
    mfem::Vector shape;
#endif
  };

  //! \brief linear form integrator imposing a uniform pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureLinearFormIntegrator final
      : public LinearFormIntegrator,
        public UniformImposedPressureBoundaryCondition::
            UniformImposedPressureFormIntegratorBase {
    //! \brief constructor
    UniformImposedPressureLinearFormIntegrator() = default;
    // MFEM API
    void AssembleRHSElementVect(const mfem::FiniteElement &e,
                                mfem::ElementTransformation &tr,
                                mfem::Vector &R) override {
      this->computeResidual(R, e, tr);
    }  // end of AssembleElementVector
    //! \brief destructor
    ~UniformImposedPressureLinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        const int o = 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule
  };   // end of struct UniformImposedPressureBoundaryCondition

  //! \brief nonlinear form implementing a uniform imposed pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureNonlinearFormIntegrator final
      : public NonlinearFormIntegrator,
        public UniformImposedPressureBoundaryCondition::
            UniformImposedPressureFormIntegratorBase {
    //! \brief constructor
    UniformImposedPressureNonlinearFormIntegrator() = default;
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
      const int dim = e.GetDim() + 1;
      const int nnodes = e.GetDof();
      K.SetSize(nnodes * dim, nnodes * dim);
      K = 0.0;
    }
    //! \brief destructor
    ~UniformImposedPressureNonlinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        const int o = 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule

  };  // end of UniformImposedPressureNonlinearFormIntegrator

  //! \brief build the loading evolution of the imposed pressure from the
  //! given function
  [[nodiscard]] static std::shared_ptr<AbstractLoadingEvolution>
  pressureLoadingEvolution(std::function<real(const real)> prvalues) {
    if (!prvalues) {
      raise("invalid evolution of the imposed pressure");
    }
    return std::make_shared<FunctionLoadingEvolution>(std::move(prvalues));
  }  // end of pressureLoadingEvolution

  //! \brief build the loading evolution of the imposed pressure from the
  //! given loading evolution
  [[nodiscard]] static std::shared_ptr<AbstractLoadingEvolution>
  pressureLoadingEvolution(std::shared_ptr<AbstractLoadingEvolution> loading) {
    if (!loading) {
      raise("invalid evolution of the imposed pressure");
    }
    return std::move(loading);
  }  // end of pressureLoadingEvolution

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          AbstractNonLinearEvolutionProblem &p, const Parameters &params)
      : finiteElementDiscretization(p.getFiniteElementDiscretization()),
        bids(getBoundariesIdentifiers(throwing, p, params, false)),
        loading_evolution(
            pressureLoadingEvolution(get<std::function<real(const real)>>(
                throwing, params, "LoadingEvolution"))),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {}

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const size_type bid,
          std::function<real(const real)> prvalues)
      : finiteElementDiscretization(fed),
        bids(1, bid),
        loading_evolution(pressureLoadingEvolution(std::move(prvalues))),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {}

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const size_type bid,
          std::shared_ptr<AbstractLoadingEvolution> loading)
      : finiteElementDiscretization(fed),
        bids(1, bid),
        loading_evolution(pressureLoadingEvolution(std::move(loading))),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {}

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const std::string_view bid,
          std::function<real(const real)> prvalues)
      : finiteElementDiscretization(fed),
        bids(getBoundariesIdentifiers(throwing, fed, bid)),
        loading_evolution(pressureLoadingEvolution(std::move(prvalues))),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {}

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const std::string_view bid,
          std::shared_ptr<AbstractLoadingEvolution> loading)
      : finiteElementDiscretization(fed),
        bids(getBoundariesIdentifiers(throwing, fed, bid)),
        loading_evolution(pressureLoadingEvolution(std::move(loading))),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {}

  [[nodiscard]] bool UniformImposedPressureBoundaryCondition::setup(
      Context &ctx, const real t, const real dt) noexcept {
    // The loading evolution may not be able to provide a value: the error is
    // reported through the context by the loading evolution itself
    auto success = true;
    const auto pressure = this->loading_evolution->getValue(ctx, t + dt);
    if (isInvalid(pressure)) {
      success = false;
    } else {
      this->nfi->setPressure(*pressure);
    }
    return isTrueOnAllProcesses(this->finiteElementDiscretization, success);
  }  // end of setup

#ifdef MFEM_USE_MPI
  bool UniformImposedPressureBoundaryCondition::addNonlinearFormIntegrator(
      Context &, NonlinearForm<true> &f, const mfem::Vector &) noexcept {
    auto &m = this->finiteElementDiscretization.getMesh<true>();
    this->boundaries_markers =
        mfem::Array<mfem_mgis::size_type>(m.bdr_attributes.Max());
    this->boundaries_markers = 0;
    for (const auto &bid : bids) {
      this->boundaries_markers[bid - 1] = 1;
    }
    f.AddBoundaryIntegrator(this->nfi, this->boundaries_markers);
    this->shallFreeIntegrator = false;
    return true;
  }    // end of addNonlinearFormIntegrator
#endif /* MFEM_USE_MPI */

  bool UniformImposedPressureBoundaryCondition::addNonlinearFormIntegrator(
      Context &, NonlinearForm<false> &f, const mfem::Vector &) noexcept {
    auto &m = this->finiteElementDiscretization.getMesh<false>();
    this->boundaries_markers =
        mfem::Array<mfem_mgis::size_type>(m.bdr_attributes.Max());
    this->boundaries_markers = 0;
    for (const auto &bid : bids) {
      this->boundaries_markers[bid - 1] = 1;
    }
    f.AddBoundaryIntegrator(this->nfi, this->boundaries_markers);
    this->shallFreeIntegrator = false;
    return true;
  }  // end of addNonlinearFormIntegrator

#ifdef MFEM_USE_MPI
  bool UniformImposedPressureBoundaryCondition::addLinearFormIntegrators(
      Context &ctx,
      BilinearForm<true> &,
      LinearForm<true> &b,
      const mfem::Vector &,
      const real t,
      const real dt) noexcept {
    const auto pressure = this->loading_evolution->getValue(ctx, t + dt);
    if (isInvalid(pressure)) {
      return false;
    }
    auto &m = this->finiteElementDiscretization.getMesh<true>();
    this->boundaries_markers =
        mfem::Array<mfem_mgis::size_type>(m.bdr_attributes.Max());
    this->boundaries_markers = 0;
    for (const auto &bid : bids) {
      this->boundaries_markers[bid - 1] = 1;
    }
    auto *form = new UniformImposedPressureLinearFormIntegrator();
    form->setPressure(*pressure);
    b.AddBoundaryIntegrator(form, this->boundaries_markers);
    return true;
  }    // end of addLinearFormIntegrators
#endif /* MFEM_USE_MPI */

  bool UniformImposedPressureBoundaryCondition::addLinearFormIntegrators(
      Context &ctx,
      BilinearForm<false> &,
      LinearForm<false> &b,
      const mfem::Vector &,
      const real t,
      const real dt) noexcept {
    const auto pressure = this->loading_evolution->getValue(ctx, t + dt);
    if (isInvalid(pressure)) {
      return false;
    }
    auto &m = this->finiteElementDiscretization.getMesh<false>();
    this->boundaries_markers =
        mfem::Array<mfem_mgis::size_type>(m.bdr_attributes.Max());
    this->boundaries_markers = 0;
    for (const auto &bid : bids) {
      this->boundaries_markers[bid - 1] = 1;
    }
    auto *form = new UniformImposedPressureLinearFormIntegrator();
    form->setPressure(*pressure);
    b.AddBoundaryIntegrator(form, this->boundaries_markers);
    return true;
  }  // end of addLinearFormIntegrators

  UniformImposedPressureBoundaryCondition::
      ~UniformImposedPressureBoundaryCondition() {
    if (this->shallFreeIntegrator) {
      delete this->nfi;
    }
  }

}  // end of namespace mfem_mgis
