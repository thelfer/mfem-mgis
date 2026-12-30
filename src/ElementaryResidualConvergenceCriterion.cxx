/*!
 * \file   src/ElementaryResidualConvergenceCriterion.cxx
 * \brief  This file implements the `ElementaryResidualConvergenceCriterion`
 * class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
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
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"

namespace mfem_mgis {

  /*!
   * \brief extract the tolerances from the given parameters
   * \param[in] throwing: dummy attribute to state that this function may
   * throw
   * \param[in] params: parameters
   * \return the relative and absolute tolerances
   * \throws std::runtime_error if a parameter is invalid
   */
  [[nodiscard]] static auto extractTolerances(attributes::Throwing,
                                              const Parameters& params) {
    struct Tolerances {
      //! \brief relative tolerance
      real relative_tolerance;
      //! \brief absolute tolerance
      real absolute_tolerance;
    };
    auto validator =
        ParametersValidator{}
            .add<real>(
                AbstractNonLinearEvolutionProblem::SolverRelativeTolerance,
                "relative tolerance on the element-wise residual")
            .add<real>(
                AbstractNonLinearEvolutionProblem::SolverAbsoluteTolerance,
                "absolute tolerance on the element-wise residual");
    validator.validate(may_throw, params);
    return Tolerances{
        .relative_tolerance = get_if<real>(
            may_throw, params,
            AbstractNonLinearEvolutionProblem::SolverRelativeTolerance, real{}),
        .absolute_tolerance = get_if<real>(
            may_throw, params,
            AbstractNonLinearEvolutionProblem::SolverAbsoluteTolerance,
            real{})};
  }  // end of extractTolerances

#ifdef MFEM_USE_MPI

  ElementaryResidualConvergenceCriterion::
      ElementaryResidualConvergenceCriterion(
          NonLinearEvolutionProblemImplementation<true>& p,
          const Parameters& params)
      : comm(p.getFiniteElementSpace().GetComm()) {
    const auto tolerances = extractTolerances(may_throw, params);
    this->relative_tolerance = tolerances.relative_tolerance;
    this->absolute_tolerance = tolerances.absolute_tolerance;
    this->is_parallel = true;
    this->parallel_problem = &p;
  }  // end of ElementaryResidualConvergenceCriterion

#endif /* MFEM_USE_MPI */

  ElementaryResidualConvergenceCriterion::
      ElementaryResidualConvergenceCriterion(
          NonLinearEvolutionProblemImplementation<false>& p,
          const Parameters& params) {
    const auto tolerances = extractTolerances(may_throw, params);
    this->relative_tolerance = tolerances.relative_tolerance;
    this->absolute_tolerance = tolerances.absolute_tolerance;
    this->is_parallel = false;
    this->sequential_problem = &p;
  }  // end of ElementaryResidualConvergenceCriterion

  bool ElementaryResidualConvergenceCriterion::setGlobalResidualReferenceNorm(
      Context&, const real) noexcept {
    // the reference residuals associated with the elements are computed from
    // the reference thermodynamic force amplitude of the behaviour
    // integrators, so the global reference residual norm is ignored
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void ElementaryResidualConvergenceCriterion::
      unsetGlobalResidualReferenceNorm() noexcept {
    // the global reference residual norm is ignored by this criterion
  }  // end of unsetGlobalResidualReferenceNorm

  std::optional<real>
  ElementaryResidualConvergenceCriterion::getGlobalResidualReferenceNorm()
      const noexcept {
    // the global reference residual norm is ignored by this criterion
    return {};
  }  // end of getGlobalResidualReferenceNorm

  bool ElementaryResidualConvergenceCriterion::setRelativeTolerance(
      Context&, const real v) noexcept {
    this->relative_tolerance = v;
    return true;
  }  // end of setRelativeTolerance

  bool ElementaryResidualConvergenceCriterion::setAbsoluteTolerance(
      Context&, const real v) noexcept {
    this->absolute_tolerance = v;
    return true;
  }  // end of setAbsoluteTolerance

  template <typename ProblemType>
  bool ElementaryResidualConvergenceCriterion::computeReferenceResiduals(
      Context& ctx, ProblemType& p) const noexcept {
    auto& fes = p.getFiniteElementSpace();
    const auto nel = static_cast<size_type>(fes.GetNE());
    this->reference_residuals.assign(nel, std::nullopt);
    for (auto e = size_type{}; e != nel; ++e) {
      const auto& fe = *(fes.GetFE(e));
      auto& tr = *(fes.GetElementTransformation(e));
      const auto m = static_cast<size_type>(tr.Attribute);
      const auto on = p.getNumberOfBehaviourIntegrators(ctx, m);
      if (isInvalid(on)) {
        return false;  // the error message has been registered
      }
      auto reference_residual = real{};
      auto found = false;
      for (auto b = size_type{}; b != *on; ++b) {
        const auto obi = p.getBehaviourIntegrator(ctx, m, b);
        if (isInvalid(obi)) {
          return ctx.registerErrorMessage("invalid behaviour integrator");
        }
        if (!obi->canComputeReferenceElementaryResidualNorm()) {
          continue;
        }
        const auto onorm =
            obi->computeReferenceElementaryResidualNorm(ctx, fe, tr);
        if (isInvalid(onorm)) {
          return false;  // the error message has been registered
        }
        reference_residual += *onorm;
        found = true;
      }
      // the elements whose material has no behaviour integrator able to
      // compute the reference elementary residual norm are not tested
      if (found) {
        this->reference_residuals[e] = reference_residual;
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
    // demand and then cached
    auto satisfied = true;
    if (this->reference_residuals.empty()) {
      satisfied = this->computeReferenceResiduals(ctx, p);
      if (!satisfied) {
        this->reference_residuals.clear();
      }
    }
    // the criterion shall test at least one element, otherwise it would be
    // vacuously satisfied
    auto any_tested = false;
    for (const auto& or_e : this->reference_residuals) {
      if (isValid(or_e)) {
        any_tested = true;
        break;
      }
    }
    auto vacuous = !any_tested;
#ifdef MFEM_USE_MPI
    if constexpr (is_par) {
      // a process owning no element or owning only elements that are not
      // tested does not prevent the convergence: the criterion is vacuously
      // satisfied only if no element is tested on any process. The check is
      // collective, so that the same error is reported on all the processes
      vacuous = isTrueOnAllProcesses(this->comm, vacuous);
    }
#endif /* MFEM_USE_MPI */
    if (satisfied && vacuous) {
      std::ignore = ctx.registerErrorMessage(
          "no element is tested by the elementary residual convergence "
          "criterion: the ReferenceThermodynamicForceAmplitude parameter "
          "shall be set for at least one behaviour integrator of the mesh");
      satisfied = false;
    }
    // element-wise check
    if (satisfied) {
      auto& fes = p.getFiniteElementSpace();
      const auto nel = static_cast<size_type>(fes.GetNE());
      mfem::Array<int> vdofs;
      for (auto e = size_type{}; e != nel; ++e) {
        // the elements whose material is not tested are skipped
        if (!isValid(this->reference_residuals[e])) {
          continue;
        }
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
        const auto tol = std::max(
            this->relative_tolerance * (*(this->reference_residuals[e])),
            this->absolute_tolerance);
        // the test is written so that it fails if the residual is not a number
        if (!(std::sqrt(sq) <= tol)) {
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
      Context& ctx, const CheckArguments& s) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->is_parallel) {
      return this->isSatisfiedImpl(ctx, s.r, *(this->parallel_problem));
    }
#endif /* MFEM_USE_MPI */
    return this->isSatisfiedImpl(ctx, s.r, *(this->sequential_problem));
  }  // end of ElementaryResidualConvergenceCriterion::isSatisfied

  void ElementaryResidualConvergenceCriterion::prepareStep(
      Context& ctx) noexcept {
    std::ignore = ctx;
    // the cached reference residuals are cleared: the reference thermodynamic
    // force amplitudes of the behaviour integrators may have changed since
    // the last resolution, see the M10 audit finding
    this->reference_residuals.clear();
  }  // end of ElementaryResidualConvergenceCriterion::prepareStep

  ElementaryResidualConvergenceCriterion::
      ~ElementaryResidualConvergenceCriterion() = default;

}  // end of namespace mfem_mgis