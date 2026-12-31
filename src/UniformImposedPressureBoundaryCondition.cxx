/*!
 * \file   src/UniformImposedPressureBoundaryCondition.cxx
 * \brief  This file implements the `UniformImposedPressureBoundaryCondition`
 * class
 * \author Thomas Helfer
 * \date   27/09/2024
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <iterator>
#include <iostream>

#include <algorithm>
#include "mfem/fem/linearform.hpp"
#include "mfem/fem/bilinearform.hpp"
#include "mfem/fem/nonlinearform.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/plinearform.hpp"
#include "mfem/fem/pbilinearform.hpp"
#include "mfem/fem/pnonlinearform.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/fem/lininteg.hpp"
#include "mfem/fem/bilininteg.hpp"
#include "mfem/fem/nonlininteg.hpp"
#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"

namespace mfem_mgis {

  //! \brief validate the parameters of the pressure boundary condition and
  //! return them: this allows the constructor to validate the parameters
  //! before those are consumed by the member initializers
  static const Parameters& validatedParameters(attributes::Throwing may_throw,
                                               const Parameters& params) {
    auto validator =
        ParametersValidator{}
            .addIncompatibleParametersList(
                std::map<std::string, std::string>{
                    {"Boundary",
                     "identifier, name or regular expression selecting the "
                     "boundary on which the pressure is applied"},
                    {"Boundaries",
                     "identifiers, names or regular expressions selecting the "
                     "boundaries on which the pressure is applied"}},
                {.required = true})
            .add<std::string, real, Parameters,
                 std::function<real(const real)>>(
                "LoadingEvolution",
                "name of a loading evolution registered in the problem, "
                "constant value of the imposed pressure, specification of a "
                "loading evolution or function returning the imposed pressure",
                {.required = true})
            .add<bool>(
                "SmallStrainHypothesis",
                "if true, the pressure is applied along the normals of the "
                "boundary in the initial configuration and it does not follow "
                "the deformation");
    validator.validate(may_throw, params);
    return params;
  }  // end of validatedParameters

  /*!
   * \brief compute the cross product of two three dimensional vectors
   * \param[in] a: first vector
   * \param[in] b: second vector
   * \param[out] out: cross product of `a` and `b`
   */
  static void crossProduct(const std::array<real, 3>& a,
                           const std::array<real, 3>& b,
                           std::array<real, 3>& out) noexcept {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
  }  // end of crossProduct

  //! \brief base class of the form integrators imposing a uniform pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureFormIntegratorBase {
    //! \brief constructor
    UniformImposedPressureFormIntegratorBase()
        : pressure(0) {}  // end of UniformImposedPressureFormIntegratorBase
    void setPressure(const real pr) { this->pressure = pr; }
    /*!
     * \brief set the small strain hypothesis
     * \param[in] b: if true, the boundary is not deformed: the pressure is
     * applied along the normals of the boundary in the initial configuration
     * and the load stiffness matrix is zero
     */
    void setSmallStrainHypothesis(const bool b) {
      this->small_strain_hypothesis = b;
    }
    /*!
     * \brief set the axisymmetrical hypothesis
     * \param[in] b: if true, the boundary is a surface of revolution whose
     * axis is the z axis: the pressure load is weighted by the circumference
     * of the circle described by the integration points
     */
    void setAxisymmetricalHypothesis(const bool b) {
      this->axisymmetrical = b;
    }
    //! \brief destructor
    virtual ~UniformImposedPressureFormIntegratorBase() = default;

   protected:
    //
    [[nodiscard]] virtual const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept = 0;
    /*!
     * \brief compute the deformed tangent vectors of the boundary at the
     * current integration point
     *
     * The tangents are computed from the deformed boundary: the boundary is
     * mapped to the physical space by the transformation `tr` and the
     * unknowns `u`, so that
     * \f$ \vec{t}_i = \partial\vec{x}/\partial\xi_i = \partial\vec{X}/\partial
     * \xi_i + \sum_b u_b\,\partial N_b/\partial\xi_i \f$, where \(N_b\) are
     * the shape functions of the boundary element.
     *
     * \param[out] tangents: deformed tangent vectors, `tangents(k, i)` is the
     * `k` th component of the `i` th tangent
     * \param[in] e: finite element
     * \param[in] tr: finite element transformation
     * \param[in] ip: integration point
     * \param[in] u: unknowns associated with the element
     */
    void computeDeformedTangents(mfem::DenseMatrix &tangents,
                                 const mfem::FiniteElement &e,
                                 mfem::ElementTransformation &tr,
                                 const mfem::IntegrationPoint &ip,
                                 const mfem::Vector &u) noexcept {
      const auto dim = e.GetDim() + 1;
      const auto nnodes = e.GetDof();
      const auto &J = tr.Jacobian();
      tangents.SetSize(dim, e.GetDim());
      if (this->small_strain_hypothesis) {
        // the boundary is not deformed: the tangents are the tangents of the
        // boundary in the initial configuration
        for (int i = 0; i != e.GetDim(); ++i) {
          for (int k = 0; k != dim; ++k) {
            tangents(k, i) = J(k, i);
          }
        }
        return;
      }
#ifdef MFEM_THREAD_SAFE
      mfem::DenseMatrix dshape;
#else
      auto &dshape = this->dshape_storage;
#endif
      dshape.SetSize(nnodes, e.GetDim());
      e.CalcDShape(ip, dshape);
      for (int i = 0; i != e.GetDim(); ++i) {
        for (int k = 0; k != dim; ++k) {
          auto v = J(k, i);
          for (int b = 0; b != nnodes; ++b) {
            // the degrees of freedom are ordered by nodes: the component k of
            // the unknown associated with the node b is u[k * nnodes + b]
            v += dshape(b, i) * u[k * nnodes + b];
          }
          tangents(k, i) = v;
        }
      }
    }  // end of computeDeformedTangents
    /*!
     * \brief compute the area vector of the deformed boundary at the current
     * integration point
     *
     * The area vector is obtained from the deformed tangent vectors, so that
     * Nanson's formula \f$ \vec{n}\,\mathrm{d}\Gamma = J\mathbf{F}^{-\top}
     * \vec{N}\,\mathrm{d}\Gamma_0 \f$ is fulfilled without computing the
     * deformation gradient nor its cofactor.
     *
     * \param[out] area: area vector of the deformed boundary
     * \param[in] e: finite element
     * \param[in] tr: finite element transformation
     * \param[in] ip: integration point
     * \param[in] u: unknowns associated with the element
     */
    void computeAreaVector(mfem::Vector &area,
                           const mfem::FiniteElement &e,
                           mfem::ElementTransformation &tr,
                           const mfem::IntegrationPoint &ip,
                           const mfem::Vector &u) noexcept {
      const auto dim = e.GetDim() + 1;
      if (dim == 1) {
        // the boundary is a point in a one dimensional problem: the pressure
        // is handled as a point force and does not depend on the unknowns. The
        // normal is directed outward, i.e. away from the adjacent element
        auto element = int{};
        auto information = int{};
        auto element_tr = mfem::IsoparametricTransformation{};
        tr.mesh->GetBdrElementAdjacentElement(tr.ElementNo, element,
                                              information);
        tr.mesh->GetElementTransformation(element, &element_tr);
        const auto center = getRadius(
            element_tr, mfem::Geometries.GetCenter(mfem::Geometry::SEGMENT));
        area.SetSize(1);
        area[0] = getRadius(tr, ip) < center ? -1 : 1;
        return;
      }
#ifdef MFEM_THREAD_SAFE
      mfem::DenseMatrix tangents;
#else
      auto &tangents = this->tangents_storage;
#endif
      this->computeDeformedTangents(tangents, e, tr, ip, u);
      area.SetSize(dim);
      if (dim == 3) {
        // \f$ \vec{n}\,\mathrm{d}\Gamma = \partial\vec{x}/\partial\xi_0
        // \times\partial\vec{x}/\partial\xi_1\,\mathrm{d}\xi_0\,\mathrm{d}
        // \xi_1 \f$
        const std::array<real, 3> t0 = {tangents(0, 0), tangents(1, 0),
                                        tangents(2, 0)};
        const std::array<real, 3> t1 = {tangents(0, 1), tangents(1, 1),
                                        tangents(2, 1)};
        std::array<real, 3> cross{};
        crossProduct(t0, t1, cross);
        for (int k = 0; k != 3; ++k) {
          area[k] = cross[k];
        }
      } else {  // dim == 2
        // the orientation of the normal is the one of mfem::CalcOrtho:
        // \f$ \vec{n}\,\mathrm{d}\Gamma = (t_y, -t_x) \f$
        area[0] = tangents(1, 0);
        area[1] = -tangents(0, 0);
      }
    }  // end of computeAreaVector
    /*!
     * \param[in] tr: finite element transformation
     * \param[in] ip: integration point
     * \param[in] u: unknowns associated with the element
     * \param[in] shape: values of the shape functions at the integration
     * point
     * \return the radius of the integration point
     */
    real getIntegrationPointRadius(mfem::ElementTransformation &tr,
                                   const mfem::IntegrationPoint &ip,
                                   const mfem::Vector &u,
                                   const mfem::Vector &shape) const noexcept {
      auto r = getRadius(tr, ip);
      if (this->small_strain_hypothesis) {
        return r;
      }
      // the pressure follows the deformation: the first coordinate of the
      // deformed position of the integration point is
      // \f$ r = X_x + \sum_b N_b u_{x,b} \f$, where the degrees of freedom
      // are ordered by nodes: the component k of the unknown associated with
      // the node b is u[k * nnodes + b]
      const auto nnodes = shape.Size();
      for (int b = 0; b != nnodes; ++b) {
        r += shape[b] * u[b];
      }
      return r;
    }  // end of getIntegrationPointRadius
    /*!
     * \brief compute the contribution of the element to the residual
     * \f[ \vec{f}_{\text{ext},a}^{(e)} = \int_{\Gamma_{0,e}} N_a\,p\,J
     * \mathbf{F}^{-\top}\vec{N}\,\mathrm{d}\Gamma_0 \f]
     * \param[in, out] R: element contribution to the residual
     * \param[in] e: finite element
     * \param[in] tr: finite element transformation
     * \param[in] u: unknowns associated with the element
     */
    void computeResidual(mfem::Vector &R,
                         const mfem::FiniteElement &e,
                         mfem::ElementTransformation &tr,
                         const mfem::Vector &u) noexcept {
      const auto dim = e.GetDim() + 1;
      const auto nnodes = e.GetDof();
      // initialize the residual
      R.SetSize(nnodes * dim);
      R = 0.0;
#ifdef MFEM_THREAD_SAFE
      mfem::Vector shape;
      mfem::Vector area;
#else
      auto &shape = this->shape_storage;
      auto &area = this->area_storage;
#endif
      shape.SetSize(nnodes);
      // selection of the integration rule
      const auto *ir = this->getIntegrationRule(e);
      // loop over the integration point
      for (int i = 0; i != ir->GetNPoints(); ++i) {
        const auto &ip = ir->IntPoint(i);
        tr.SetIntPoint(&ip);
        // computation of the shape functions
        e.CalcShape(ip, shape);
        // computation of the area vector of the deformed boundary
        this->computeAreaVector(area, e, tr, ip, u);
        // computation of the external forces
        auto w = ip.weight * (this->pressure);
        if (this->axisymmetrical) {
          // the boundary is a surface of revolution whose axis is the z axis:
          // the area measure is \f$ \mathrm{d}\Gamma = 2\pi r\,\mathrm{d}s
          // \f$, where \f$ r \f$ is the radius of the integration point. In one
          // dimensional problems, this is the area per unit of height
          w *= getCircumference(
              this->getIntegrationPointRadius(tr, ip, u, shape));
        }
        for (int ni = 0; ni != nnodes; ++ni) {
          for (int c = 0; c != dim; ++c) {
            R[ni + c * nnodes] += w * area[c] * shape[ni];
          }
        }
      }
    }  // end of computeResidual
    /*!
     * \brief compute the contribution of the element to the jacobian matrix
     *
     * The jacobian matrix is the derivative of the residual with respect to
     * the unknowns. It is the load stiffness matrix
     * \f[ \mathbf{K}_{p,ab} = \int_{\Gamma_{0,e}} N_a\,p\,\partial(J
     * \mathbf{F}^{-\top}\vec{N})/\partial\vec{u}_b\,\mathrm{d}\Gamma_0 \f],
     * which is not symmetric.
     *
     * \param[in, out] K: element contribution to the jacobian matrix
     * \param[in] e: finite element
     * \param[in] tr: finite element transformation
     * \param[in] u: unknowns associated with the element
     */
    void computeLoadStiffness(mfem::DenseMatrix &K,
                              const mfem::FiniteElement &e,
                              mfem::ElementTransformation &tr,
                              const mfem::Vector &u) noexcept {
      const auto dim = e.GetDim() + 1;
      const auto nnodes = e.GetDof();
      K.SetSize(nnodes * dim, nnodes * dim);
      K = 0.0;
      if (this->small_strain_hypothesis || (dim == 1)) {
        // the boundary is not deformed, or it is a point in a one dimensional
        // problem: the pressure is handled as a point force and does not
        // depend on the unknowns
        return;
      }
#ifdef MFEM_THREAD_SAFE
      mfem::Vector shape;
      mfem::DenseMatrix dshape;
      mfem::DenseMatrix tangents;
#else
      auto &shape = this->shape_storage;
      auto &dshape = this->dshape_storage;
      auto &tangents = this->tangents_storage;
#endif
      shape.SetSize(nnodes);
      const auto *ir = this->getIntegrationRule(e);
      for (int i = 0; i != ir->GetNPoints(); ++i) {
        const auto &ip = ir->IntPoint(i);
        tr.SetIntPoint(&ip);
        e.CalcShape(ip, shape);
        this->computeDeformedTangents(tangents, e, tr, ip, u);
        dshape.SetSize(nnodes, e.GetDim());
        e.CalcDShape(ip, dshape);
        const auto w = ip.weight * this->pressure;
        if (dim == 3) {
          const std::array<real, 3> t0 = {tangents(0, 0), tangents(1, 0),
                                          tangents(2, 0)};
          const std::array<real, 3> t1 = {tangents(0, 1), tangents(1, 1),
                                          tangents(2, 1)};
          // \f$ \partial(\vec{t}_0\times\vec{t}_1)/\partial u_{b,j} =
          // \partial N_b/\partial\xi_0\,(\vec{e}_j\times\vec{t}_1) +
          // \partial N_b/\partial\xi_1\,(\vec{t}_0\times\vec{e}_j) \f$
          for (int b = 0; b != nnodes; ++b) {
            const auto ds0 = dshape(b, 0);
            const auto ds1 = dshape(b, 1);
            for (int j = 0; j != 3; ++j) {
              std::array<real, 3> ej{};
              ej[j] = 1.0;
              std::array<real, 3> c1{};
              std::array<real, 3> c2{};
              crossProduct(ej, t1, c1);  // \f$ \vec{e}_j\times\vec{t}_1 \f$
              crossProduct(t0, ej, c2);  // \f$ \vec{t}_0\times\vec{e}_j \f$
              for (int a = 0; a != nnodes; ++a) {
                const auto s = w * shape[a];
                for (int k = 0; k != 3; ++k) {
                  K(a + k * nnodes, b + j * nnodes) +=
                      s * (ds0 * c1[k] + ds1 * c2[k]);
                }
              }
            }
          }
        } else {  // dim == 2
          // \f$ \vec{A} = (t_y, -t_x) \f$, so that
          // \f$ \partial A_x/\partial u_{b,y} = \partial N_b/\partial\xi_0
          // \f$ and \f$ \partial A_y/\partial u_{b,x} = -\partial N_b/\partial
          // \xi_0 \f$
          // If the axisymmetrical hypothesis holds, the area measure is
          // \f$ \mathrm{d}\Gamma = 2\pi r\,\mathrm{d}s \f$, where \f$ r \f$
          // is the radius of the deformed integration point: it does not
          // depend on the axial displacements, but its derivative with
          // respect to the radial displacement of the node \f$ b \f$ is
          // \f$ 2\pi N_b \f$
          const auto wr =
              this->axisymmetrical
                  ? w * getCircumference(
                            this->getIntegrationPointRadius(tr, ip, u, shape))
                  : w;
          for (int b = 0; b != nnodes; ++b) {
            const auto ds0 = dshape(b, 0);
            for (int a = 0; a != nnodes; ++a) {
              const auto s = wr * shape[a] * ds0;
              K(a, b + nnodes) += s;  // \f$ K_{x,y} \f$
              K(a + nnodes, b) -= s;  // \f$ K_{y,x} \f$
              if (this->axisymmetrical) {
                const auto s_axi = w * getCircumference(shape[b]) * shape[a];
                K(a, b) += s_axi * tangents(1, 0);           // \f$ K_{x,x} \f$
                K(a + nnodes, b) -= s_axi * tangents(0, 0);  // \f$ K_{y,x} \f$
              }
            }
          }
        }
      }
    }  // end of computeLoadStiffness

    real pressure;
    //! \brief if the small strain hypothesis holds, see
    //! `setSmallStrainHypothesis`
    bool small_strain_hypothesis = true;
    //! \brief if the axisymmetrical hypothesis holds, see
    //! `setAxisymmetricalHypothesis`
    bool axisymmetrical = false;

#ifndef MFEM_THREAD_SAFE
   private:
    //! \brief storage for the value of the shape functions
    mfem::Vector shape_storage;
    //! \brief storage for the area vector of the deformed boundary
    mfem::Vector area_storage;
    //! \brief storage for the derivatives of the shape functions
    mfem::DenseMatrix dshape_storage;
    //! \brief storage for the deformed tangent vectors
    mfem::DenseMatrix tangents_storage;
#endif
  };

  /*!
   * \brief base class of the form integrators added to the forms of the
   * prediction system
   *
   * The linear and the bilinear form integrators do not receive the unknowns
   * from MFEM: they extract the unknowns of the boundary element from the
   * solution at the beginning of the time step.
   */
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressurePredictionFormIntegratorBase
      : public UniformImposedPressureFormIntegratorBase {
    //! \brief constructor (parallel computations)
#ifdef MFEM_USE_MPI
    UniformImposedPressurePredictionFormIntegratorBase(
        const FiniteElementSpace<true> *pfes, const mfem::Vector *u0)
        : pfespace(pfes), fespace(nullptr), u(u0) {}
#endif
    //! \brief constructor (serial computations)
    UniformImposedPressurePredictionFormIntegratorBase(
        const FiniteElementSpace<false> *fes, const mfem::Vector *u0)
        :
#ifdef MFEM_USE_MPI
          pfespace(nullptr),
#endif
          fespace(fes),
          u(u0) {}  // end of
                  // UniformImposedPressurePredictionFormIntegratorBase
    //! \brief destructor
    ~UniformImposedPressurePredictionFormIntegratorBase() override = default;

   protected:
    /*!
     * \brief extract the unknowns of the boundary element
     * \param[out] u_e: unknowns of the boundary element
     * \param[in] tr: finite element transformation
     */
    void extractUnknowns(mfem::Vector &u_e,
                         mfem::ElementTransformation &tr) const noexcept {
      auto vdofs = mfem::Array<int>{};
#ifdef MFEM_USE_MPI
      if (this->pfespace != nullptr) {
        this->pfespace->GetBdrElementVDofs(tr.ElementNo, vdofs);
      } else {
        this->fespace->GetBdrElementVDofs(tr.ElementNo, vdofs);
      }
#else
      this->fespace->GetBdrElementVDofs(tr.ElementNo, vdofs);
#endif
      u_e.SetSize(vdofs.Size());
      for (int i = 0; i != vdofs.Size(); ++i) {
        u_e[i] = (*this->u)[vdofs[i]];
      }
    }  // end of extractUnknowns

#ifdef MFEM_USE_MPI
    //! \brief finite element space for parallel computations
    const FiniteElementSpace<true> *const pfespace;
#endif
    //! \brief finite element space for serial computations
    const FiniteElementSpace<false> *const fespace;
    //! \brief solution at the beginning of the time step
    const mfem::Vector *const u;
#ifndef MFEM_THREAD_SAFE
    //! \brief storage for the unknowns of the processed boundary element
    mutable mfem::Vector u_e_storage;
#endif
  };

  //! \brief linear form integrator imposing a uniform pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureLinearFormIntegrator final
      : public LinearFormIntegrator,
        public UniformImposedPressureBoundaryCondition::
            UniformImposedPressurePredictionFormIntegratorBase {
    //! \brief constructor (parallel computations)
#ifdef MFEM_USE_MPI
    UniformImposedPressureLinearFormIntegrator(
        const FiniteElementSpace<true> *pfes, const mfem::Vector *u0)
        : UniformImposedPressurePredictionFormIntegratorBase(pfes,
                                                             u0) {}
#endif
    //! \brief constructor (serial computations)
    UniformImposedPressureLinearFormIntegrator(
        const FiniteElementSpace<false> *fes, const mfem::Vector *u0)
        : UniformImposedPressurePredictionFormIntegratorBase(fes, u0) {
  }  // end of UniformImposedPressureLinearFormIntegrator
    // MFEM API
    void AssembleRHSElementVect(const mfem::FiniteElement &e,
                                mfem::ElementTransformation &tr,
                                mfem::Vector &R) override {
#ifdef MFEM_THREAD_SAFE
      mfem::Vector u_e;
      this->extractUnknowns(u_e, tr);
      this->computeResidual(R, e, tr, u_e);
#else
      this->extractUnknowns(this->u_e_storage, tr);
      this->computeResidual(R, e, tr, this->u_e_storage);
#endif
    }  // end of AssembleRHSElementVect
    //! \brief destructor
    ~UniformImposedPressureLinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        // Under the axisymmetrical hypothesis, the integrand involves the
        // radius of the integration point, whose polynomial degree is the
        // one of the element transformation. The integrand is integrated
        // exactly if this degree does not exceed the one of the finite element
        const int o =
            this->axisymmetrical ? 4 * e.GetOrder() : 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule
  };   // end of struct UniformImposedPressureBoundaryCondition

  //! \brief bilinear form integrator computing the load stiffness induced by
  //! a uniform pressure
  struct UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBilinearFormIntegrator final
      : public BilinearFormIntegrator,
        public UniformImposedPressureBoundaryCondition::
            UniformImposedPressurePredictionFormIntegratorBase {
    //! \brief constructor (parallel computations)
#ifdef MFEM_USE_MPI
    UniformImposedPressureBilinearFormIntegrator(
        const FiniteElementSpace<true> *pfes, const mfem::Vector *u0)
        : UniformImposedPressurePredictionFormIntegratorBase(pfes,
                                                             u0) {}
#endif
    //! \brief constructor (serial computations)
    UniformImposedPressureBilinearFormIntegrator(
        const FiniteElementSpace<false> *fes, const mfem::Vector *u0)
        : UniformImposedPressurePredictionFormIntegratorBase(fes, u0) {
  }  // end of UniformImposedPressureBilinearFormIntegrator
    // MFEM API
    void AssembleElementMatrix(const mfem::FiniteElement &e,
                               mfem::ElementTransformation &tr,
                               mfem::DenseMatrix &K) override {
#ifdef MFEM_THREAD_SAFE
      mfem::Vector u_e;
      this->extractUnknowns(u_e, tr);
      this->computeLoadStiffness(K, e, tr, u_e);
#else
      this->extractUnknowns(this->u_e_storage, tr);
      this->computeLoadStiffness(K, e, tr, this->u_e_storage);
#endif
    }  // end of AssembleElementMatrix
    //! \brief destructor
    ~UniformImposedPressureBilinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        // Under the axisymmetrical hypothesis, the integrand involves the
        // radius of the integration point, whose polynomial degree is the
        // one of the element transformation. The integrand is integrated
        // exactly if this degree does not exceed the one of the finite element
        const int o =
            this->axisymmetrical ? 4 * e.GetOrder() : 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule
  };  // end of UniformImposedPressureBilinearFormIntegrator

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
                               const mfem::Vector &u,
                               mfem::Vector &R) override {
      this->computeResidual(R, e, tr, u);
    }  // end of AssembleElementVector

    void AssembleElementGrad(const mfem::FiniteElement &e,
                             mfem::ElementTransformation &tr,
                             const mfem::Vector &u,
                             mfem::DenseMatrix &K) override {
      this->computeLoadStiffness(K, e, tr, u);
    }  // end of AssembleElementGrad
    //! \brief destructor
    ~UniformImposedPressureNonlinearFormIntegrator() override = default;

   protected:
    [[nodiscard]] const mfem::IntegrationRule *getIntegrationRule(
        const mfem::FiniteElement &e) const noexcept override {
      const auto *ir = this->IntRule;
      if (ir == nullptr) {
        // Under the axisymmetrical hypothesis, the integrand involves the
        // radius of the integration point, whose polynomial degree is the
        // one of the element transformation. The integrand is integrated
        // exactly if this degree does not exceed the one of the finite element
        const int o =
            this->axisymmetrical ? 4 * e.GetOrder() : 2 * e.GetOrder();
        return &mfem::IntRules.Get(e.GetGeomType(), o);
      }
      return ir;
    }  // end of getIntegrationRule

  };  // end of UniformImposedPressureNonlinearFormIntegrator

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          Context& ctx,
          AbstractNonLinearEvolutionProblem &p, const Parameters &params)
      : finiteElementDiscretization(p.getFiniteElementDiscretization()),
        bids(getBoundariesIdentifiers(
            throwing, p, validatedParameters(may_throw, params), false)),
        loading_evolution(ctx, p, validatedParameters(may_throw, params),
                          "LoadingEvolution"),
        small_strain_hypothesis(
            contains(validatedParameters(may_throw, params),
                     "SmallStrainHypothesis")
                ? get<bool>(may_throw,
                            validatedParameters(may_throw, params),
                            "SmallStrainHypothesis")
                : false),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {
    if ((!this->small_strain_hypothesis) &&
        (p.getHypothesis() == Hypothesis::PLANESTRESS)) {
      raise("UniformImposedPressureBoundaryCondition: the finite strain "
            "formulation of the pressure boundary condition cannot be used "
            "with the plane stress hypothesis, since the out-of-plane "
            "component of the deformation gradient is not known; set the "
            "SmallStrainHypothesis parameter to true to use the small strain "
            "formulation");
    }
    if ((!this->small_strain_hypothesis) &&
        isAxisymmetrical(p.getHypothesis()) &&
        (p.getHypothesis() != Hypothesis::AXISYMMETRICAL)) {
      raise(
          "UniformImposedPressureBoundaryCondition: the finite strain "
          "formulation of the pressure boundary condition cannot be used "
          "with the axisymmetrical generalised hypotheses, since the axial "
          "component of the deformation gradient is not known; set the "
          "SmallStrainHypothesis parameter to true to use the small strain "
          "formulation");
    }
    this->axisymmetrical = isAxisymmetrical(p.getHypothesis());
    this->nfi->setSmallStrainHypothesis(this->small_strain_hypothesis);
    this->nfi->setAxisymmetricalHypothesis(this->axisymmetrical);
  }  // end of
     // UniformImposedPressureBoundaryCondition

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const size_type bid,
          std::function<real(const real)> prvalues,
          const bool small_strain)
      : finiteElementDiscretization(fed),
        bids(1, bid),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(prvalues))),
        small_strain_hypothesis(small_strain),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {
    this->nfi->setSmallStrainHypothesis(this->small_strain_hypothesis);
  }

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const size_type bid,
          std::shared_ptr<AbstractLoadingEvolution> loading,
          const bool small_strain)
      : finiteElementDiscretization(fed),
        bids(1, bid),
        loading_evolution(std::move(loading)),
        small_strain_hypothesis(small_strain),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {
    this->nfi->setSmallStrainHypothesis(this->small_strain_hypothesis);
  }

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const std::string_view bid,
          std::function<real(const real)> prvalues,
          const bool small_strain)
      : finiteElementDiscretization(fed),
        bids(getBoundariesIdentifiers(throwing, fed, bid)),
        loading_evolution(
            std::make_shared<FunctionLoadingEvolution>(std::move(prvalues))),
        small_strain_hypothesis(small_strain),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {
    this->nfi->setSmallStrainHypothesis(this->small_strain_hypothesis);
  }

  UniformImposedPressureBoundaryCondition::
      UniformImposedPressureBoundaryCondition(
          const FiniteElementDiscretization &fed,
          const std::string_view bid,
          std::shared_ptr<AbstractLoadingEvolution> loading,
          const bool small_strain)
      : finiteElementDiscretization(fed),
        bids(getBoundariesIdentifiers(throwing, fed, bid)),
        loading_evolution(std::move(loading)),
        small_strain_hypothesis(small_strain),
        nfi(new UniformImposedPressureNonlinearFormIntegrator) {
    this->nfi->setSmallStrainHypothesis(this->small_strain_hypothesis);
  }

  OptionalReference<const LoadingEvolutionManager>
  UniformImposedPressureBoundaryCondition::getLoadingEvolutionManager()
      const noexcept {
    return this->loading_evolution.getLoadingEvolutionManager();
  }  // end of getLoadingEvolutionManager

  bool UniformImposedPressureBoundaryCondition::checkCompatibility(
      const Hypothesis h) const noexcept {
    return this->axisymmetrical == isAxisymmetrical(h);
  }  // end of checkCompatibility

  [[nodiscard]] bool UniformImposedPressureBoundaryCondition::setup(
      Context &ctx, const real t, const real dt) noexcept {
    // The loading evolution may not be able to provide a value: the errors
    // are reported through the context by the handle and by the loading
    // evolution itself
    auto success = true;
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      success = false;
    } else {
      const auto pressure = (*evolution)->getValue(ctx, t + dt);
      if (isInvalid(pressure)) {
        success = false;
      } else {
        this->nfi->setPressure(*pressure);
      }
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
      BilinearForm<true> &a,
      LinearForm<true> &b,
      const mfem::Vector &u,
      const real t,
      const real dt) noexcept {
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto pressure = (*evolution)->getValue(ctx, t + dt);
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
    const auto &fespace =
        this->finiteElementDiscretization.getFiniteElementSpace<true>();
    auto *form = new UniformImposedPressureLinearFormIntegrator(&fespace, &u);
    form->setPressure(*pressure);
    form->setSmallStrainHypothesis(this->small_strain_hypothesis);
    form->setAxisymmetricalHypothesis(this->axisymmetrical);
    b.AddBoundaryIntegrator(form, this->boundaries_markers);
    if (!this->small_strain_hypothesis) {
      // the load stiffness matrix is only required when the pressure follows
      // the deformation
      auto *stiffness =
          new UniformImposedPressureBilinearFormIntegrator(&fespace, &u);
      stiffness->setPressure(*pressure);
      stiffness->setSmallStrainHypothesis(this->small_strain_hypothesis);
      stiffness->setAxisymmetricalHypothesis(this->axisymmetrical);
      a.AddBoundaryIntegrator(stiffness, this->boundaries_markers);
    }
    return true;
  }    // end of addLinearFormIntegrators
#endif /* MFEM_USE_MPI */

  bool UniformImposedPressureBoundaryCondition::addLinearFormIntegrators(
      Context &ctx,
      BilinearForm<false> &a,
      LinearForm<false> &b,
      const mfem::Vector &u,
      const real t,
      const real dt) noexcept {
    const auto evolution = this->loading_evolution.get(ctx);
    if (isInvalid(evolution)) {
      return false;
    }
    const auto pressure = (*evolution)->getValue(ctx, t + dt);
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
    const auto &fespace =
        this->finiteElementDiscretization.getFiniteElementSpace<false>();
    auto *form = new UniformImposedPressureLinearFormIntegrator(&fespace, &u);
    form->setPressure(*pressure);
    form->setSmallStrainHypothesis(this->small_strain_hypothesis);
    form->setAxisymmetricalHypothesis(this->axisymmetrical);
    b.AddBoundaryIntegrator(form, this->boundaries_markers);
    if (!this->small_strain_hypothesis) {
      // the load stiffness matrix is only required when the pressure follows
      // the deformation
      auto *stiffness =
          new UniformImposedPressureBilinearFormIntegrator(&fespace, &u);
      stiffness->setPressure(*pressure);
      stiffness->setSmallStrainHypothesis(this->small_strain_hypothesis);
      stiffness->setAxisymmetricalHypothesis(this->axisymmetrical);
      a.AddBoundaryIntegrator(stiffness, this->boundaries_markers);
    }
    return true;
  }  // end of addLinearFormIntegrators

  UniformImposedPressureBoundaryCondition::
      ~UniformImposedPressureBoundaryCondition() {
    if (this->shallFreeIntegrator) {
      delete this->nfi;
    }
  }

}  // end of namespace mfem_mgis