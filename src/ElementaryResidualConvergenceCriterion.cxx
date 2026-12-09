/*!
 * \file   src/ElementaryResidualConvergenceCriterion.cxx
 * \brief  This file implements the `ElementaryResidualConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "mfem/fem/fespace.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pfespace.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"

namespace mfem_mgis {

  namespace {

    using Problem = AbstractNonLinearEvolutionProblem;

    //! \brief the tolerances of a convergence criterion
    struct Tolerances {
      //! \brief relative tolerance
      real rel_tol;
      //! \brief absolute tolerance
      real abs_tol;
    };

    /*!
     * \brief extract the tolerances from the given parameters
     * \param[in] params: parameters
     * \return the tolerances
     * \throws std::runtime_error if a parameter is invalid
     */
    auto extractTolerances(const Parameters& params) {
      auto validator =
          ParametersValidator{}
              .add<real>(Problem::SolverRelativeTolerance,
                         "relative tolerance on the element-wise residual")
              .add<real>(Problem::SolverAbsoluteTolerance,
                         "absolute tolerance on the element-wise residual");
      validator.validate(may_throw, params);
      return Tolerances{
          .rel_tol = get_if<real>(may_throw, params,
                                  Problem::SolverRelativeTolerance, real{}),
          .abs_tol = get_if<real>(may_throw, params,
                                  Problem::SolverAbsoluteTolerance, real{})};
    }

    /*!
     * \brief extract the behaviour integrators selection from the given
     * parameters
     * \param[in] params: parameters
     * \return the selection of the behaviour integrators
     * \throws std::runtime_error if a parameter is invalid
     */
    auto extractSelection(const Parameters& params) {
      return getBehaviourIntegratorsSelection(may_throw, params);
    }

  }  // end of anonymous namespace

#ifdef MFEM_USE_MPI

  ElementaryResidualConvergenceCriterion::ElementaryResidualConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& params)
      : comm(p.getFiniteElementSpace().GetComm()) {
    const auto tolerances = extractTolerances(params);
    this->rel_tol = tolerances.rel_tol;
    this->abs_tol = tolerances.abs_tol;
    const auto selection = extractSelection(params);
    this->behaviour_integrator_index = selection.index;
    this->all_behaviour_integrators = selection.all;
    this->is_parallel = true;
    this->parallel_problem = &p;
  }  // end of ElementaryResidualConvergenceCriterion

#endif /* MFEM_USE_MPI */

  ElementaryResidualConvergenceCriterion::ElementaryResidualConvergenceCriterion(
      NonLinearEvolutionProblemImplementation<false>& p,
      const Parameters& params) {
    const auto tolerances = extractTolerances(params);
    this->rel_tol = tolerances.rel_tol;
    this->abs_tol = tolerances.abs_tol;
    const auto selection = extractSelection(params);
    this->behaviour_integrator_index = selection.index;
    this->all_behaviour_integrators = selection.all;
    this->is_parallel = false;
    this->sequential_problem = &p;
  }  // end of ElementaryResidualConvergenceCriterion

  bool ElementaryResidualConvergenceCriterion::setReferenceResidualNorm(
      Context& ctx, const real v) noexcept {
    if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    this->reference_residual_norm = v;
    // the reference residuals associated with the elements must be computed
    // again
    this->reference_residuals_are_valid = false;
    return true;
  }  // end of setReferenceResidualNorm

  void ElementaryResidualConvergenceCriterion::unsetReferenceResidualNorm() noexcept {
    this->reference_residual_norm.reset();
    this->reference_residuals_are_valid = false;
  }  // end of unsetReferenceResidualNorm

  std::optional<real>
  ElementaryResidualConvergenceCriterion::getReferenceResidualNorm() const noexcept {
    return this->reference_residual_norm;
  }  // end of getReferenceResidualNorm

  template <typename ProblemType>
  bool ElementaryResidualConvergenceCriterion::computeReferenceResiduals(
      Context& ctx, const real r, ProblemType& p) const noexcept {
    auto& fes = p.getFiniteElementSpace();
    const auto nel = static_cast<size_type>(fes.GetNE());
    this->reference_residuals.assign(nel, real{});
    const BehaviourIntegratorsSelection selection{
        .index = this->behaviour_integrator_index,
        .all = this->all_behaviour_integrators};
    mfem::Vector elt_forces;
    for (auto e = size_type{}; e != nel; ++e) {
      const auto& fe = *(fes.GetFE(e));
      auto& tr = *(fes.GetElementTransformation(e));
      const auto obis = getSelectedBehaviourIntegrators(
          ctx, p, static_cast<size_type>(tr.Attribute), selection);
      if (isInvalid(obis)) {
        return false;  // the error message has been registered
      }
      auto& Rref = this->reference_residuals[e];
      Rref = real{};
      for (auto b = obis->first; b != obis->second; ++b) {
        const auto obi = p.getBehaviourIntegrator(
            ctx, static_cast<size_type>(tr.Attribute), b);
        if (isInvalid(obi)) {
          return ctx.registerErrorMessage("invalid behaviour integrator");
        }
        const auto om = obi->getMaterial(ctx);
        if (isInvalid(om)) {
          return ctx.registerErrorMessage("invalid material");
        }
        const auto& ir = obi->getIntegrationRule(fe, tr);
        const auto& qspace = om->getPartialQuadratureSpace();
        auto& s1 = om->s1;
        const auto stride =
            static_cast<size_type>(s1.thermodynamic_forces_stride);
        const auto eoffset =
            static_cast<size_type>(qspace.getOffset(tr.ElementNo));
        const auto nq = static_cast<size_type>(ir.GetNPoints());
        // save the thermodynamic forces at the integration points of the
        // element
        std::vector<real> saved(nq * stride);
        for (auto q = size_type{}; q != nq; ++q) {
          const auto s =
              s1.thermodynamic_forces.subspan((eoffset + q) * stride, stride);
          std::copy(s.begin(), s.end(), saved.begin() + q * stride);
        }
        // reference load families: the k-th component of the thermodynamic
        // forces is set to r and the others are set to zero
        for (auto k = size_type{}; k != stride; ++k) {
          for (auto q = size_type{}; q != nq; ++q) {
            auto s =
                s1.thermodynamic_forces.subspan((eoffset + q) * stride, stride);
            for (auto j = size_type{}; j != stride; ++j) {
              s[j] = (k == j) ? r : real{};
            }
          }
          obi->computeInnerForces(elt_forces, fe, tr);
          Rref += std::sqrt(mfem::InnerProduct(elt_forces, elt_forces));
        }
        // restore the thermodynamic forces
        for (auto q = size_type{}; q != nq; ++q) {
          auto s =
              s1.thermodynamic_forces.subspan((eoffset + q) * stride, stride);
          std::copy(saved.begin() + q * stride,
                    saved.begin() + (q + 1) * stride, s.begin());
        }
      }
    }
    return true;
  }  // end of ElementaryResidualConvergenceCriterion::computeReferenceResiduals

  template <typename ProblemType>
  bool ElementaryResidualConvergenceCriterion::isSatisfiedImpl(
      Context& ctx, const mfem::Vector& r, ProblemType& p) const noexcept {
#ifdef MFEM_USE_MPI
    constexpr const bool is_par =
        std::is_same_v<std::remove_cvref_t<ProblemType>,
                       NonLinearEvolutionProblemImplementation<true>>;
#else  /* MFEM_USE_MPI */
    constexpr const bool is_par = false;
#endif /* MFEM_USE_MPI */
    // the reference residual norm is calibrated on the residual computed at
    // the first call to isSatisfied if it is not set
    if (!this->reference_residual_norm.has_value()) {
      auto sq_norm = real{};
      if constexpr (is_par) {
#ifdef MFEM_USE_MPI
        sq_norm = this->comm != MPI_COMM_NULL
                      ? mfem::InnerProduct(this->comm, r, r)
                      : mfem::InnerProduct(r, r);
#endif /* MFEM_USE_MPI */
      } else {
        sq_norm = mfem::InnerProduct(r, r);
      }
      this->reference_residual_norm = std::sqrt(sq_norm);
      this->reference_residuals_are_valid = false;
    }
    const auto r_ref = *(this->reference_residual_norm);
    // in parallel, the residual is gathered over all the processes so that the
    // restriction to the elements owned by the current process is exact
#ifdef MFEM_USE_MPI
    [[maybe_unused]] std::vector<real> gathered;
    if constexpr (is_par) {
      const auto ltdof = r.Size();
      const auto nranks = getMPISize(this->comm);
      std::vector<int> recvcounts(nranks);
      MPI_Allgather(&ltdof, 1, MPI_INT, recvcounts.data(), 1, MPI_INT,
                    this->comm);
      std::vector<int> displs(nranks, 0);
      auto total = 0;
      for (auto i = 0; i != nranks; ++i) {
        displs[i] = total;
        total += recvcounts[i];
      }
      gathered.resize(total);
      MPI_Allgatherv(r.GetData(), ltdof, mpi_type<real>, gathered.data(),
                     recvcounts.data(), displs.data(), mpi_type<real>,
                     this->comm);
    }
#endif /* MFEM_USE_MPI */
    // the reference residuals associated with the elements are computed on
    // demand
    auto satisfied = true;
    if (!this->reference_residuals_are_valid) {
      satisfied = this->computeReferenceResiduals(ctx, r_ref, p);
      this->reference_residuals_are_valid = satisfied;
    }
    // element-wise check
    if (satisfied) {
      auto& fes = p.getFiniteElementSpace();
      const auto nel = static_cast<size_type>(fes.GetNE());
      mfem::Array<int> vdofs;
      for (auto e = size_type{}; e != nel; ++e) {
        fes.GetElementVDofs(e, vdofs);
        auto sq = real{};
        if constexpr (is_par) {
#ifdef MFEM_USE_MPI
          for (auto k = 0; k != vdofs.Size(); ++k) {
            const auto gtdof =
                static_cast<size_type>(fes.GetGlobalTDofNumber(vdofs[k]));
            const auto v = gathered[gtdof];
            sq += v * v;
          }
#endif /* MFEM_USE_MPI */
        } else {
          for (auto k = 0; k != vdofs.Size(); ++k) {
            const auto v = r[vdofs[k]];
            sq += v * v;
          }
        }
        const auto tol = std::max(this->rel_tol * this->reference_residuals[e],
                                  this->abs_tol);
        if (std::sqrt(sq) > tol) {
          satisfied = false;
          break;
        }
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (is_par) {
      return isTrueOnAllProcesses(this->comm, satisfied);
    }
#endif /* MFEM_USE_MPI */
    return satisfied;
  }  // end of ElementaryResidualConvergenceCriterion::isSatisfiedImpl

  bool ElementaryResidualConvergenceCriterion::isSatisfied(
      Context& ctx, const mfem::Vector& r) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->is_parallel) {
      return this->isSatisfiedImpl(ctx, r, *(this->parallel_problem));
    }
#endif /* MFEM_USE_MPI */
    return this->isSatisfiedImpl(ctx, r, *(this->sequential_problem));
  }  // end of ElementaryResidualConvergenceCriterion::isSatisfied

  ElementaryResidualConvergenceCriterion::~ElementaryResidualConvergenceCriterion() = default;

}  // end of namespace mfem_mgis