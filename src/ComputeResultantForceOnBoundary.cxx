/*!
 * \file   src/ComputeResultantForceOnBoundary.cxx
 * \brief  This file implements the `ComputeResultantForceOnBoundary` class
 * \author Thomas Helfer
 * \date   28/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <utility>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/BoundaryUtilities.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/ComputeResultantForceOnBoundary.hxx"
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

  static void writeOuputFileHeader(std::ofstream& out,
                                   const size_type bid,
                                   const size_type nc) {
    out << "# first column: time\n";
    for (size_type i = 0; i != nc; ++i) {
      out << "# " << i + 2 << "th column: " << i + 1
          << " component of the resultant of the inner forces on boundary '"
          << bid << "'\n";
    }
  }  // end of writeOuputFileHeader

  static void writeResultantForce(std::ofstream& out,
                                  const mfem::Vector& F,
                                  const real t) {
    out << t;
    for (size_type i = 0; i != F.Size(); ++i) {
      out << " " << F[i];
    }
    out << std::endl;
  }  // end of writeResultantForce

  ComputeResultantForceOnBoundaryCommon::ComputeResultantForceOnBoundaryCommon(
      std::vector<std::pair<size_type, std::vector<std::vector<size_type>>>>
          edofs,
      const size_type i,
      const BehaviourIntegratorsSelection& s)
      : elts_dofs(std::move(edofs)),
        bid(i),
        behaviour_integrators(s) {
  }  // end of ComputeResultantForceOnBoundaryCommon

#ifdef MFEM_USE_MPI

  ComputeResultantForceOnBoundary<true>::ComputeResultantForceOnBoundary(
      NonLinearEvolutionProblemImplementation<true>& p,
      const Parameters& params)
      : ComputeResultantForceOnBoundaryCommon(
            getElementsDegreesOfFreedomOnBoundary<true>(
                p,
                getBoundaryIdentifier(throwing, p,
                                      validatedParameters(
                                          throwing, params,
                                          std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"}))),
            getBoundaryIdentifier(throwing, p,
                                  validatedParameters(
                                      throwing, params,
                                      std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"})),
            getBehaviourIntegratorsSelection(
                throwing,
                validatedParameters(throwing, params,
                                    std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"}))) {
    int rank;
    MPI_Comm_rank(getMPICommunicator(p), &rank);
    if (rank == 0) {
      const auto& f = get<std::string>(throwing, params, "OutputFileName");
      this->out.open(f);
      if (!this->out) {
        raise("can't open file '" + f + "'");
      }
      const auto fed = p.getFiniteElementDiscretization();
      writeOuputFileHeader(this->out, this->bid, getNumberOfComponents(fed));
    }
  }  // end of ComputeResultantForceOnBoundary

  bool ComputeResultantForceOnBoundary<true>::executeInitialPostProcessing(
      Context&,
      NonLinearEvolutionProblemImplementation<true>&,
      const real) noexcept {
    return true;
  }  // end of executeInitialPostProcessing

  bool ComputeResultantForceOnBoundary<true>::execute(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<true>& p,
      const real t,
      const real dt) noexcept {
    mfem::Vector F;
    if (!computeResultantForceOnBoundary(ctx, F, p, this->elts_dofs,
                                         this->behaviour_integrators)) {
      return false;
    }
    //
    int rank;
    MPI_Comm_rank(getMPICommunicator(p), &rank);
    mfem::Vector gF;
    gF.SetSize(F.Size());
    MPI_Reduce(F.GetData(), gF.GetData(), F.Size(), MPI_DOUBLE, MPI_SUM, 0,
               getMPICommunicator(p));
    if (rank == 0) {
      writeResultantForce(this->out, gF, t + dt);
    }
    return true;
  }  // end of execute

  ComputeResultantForceOnBoundary<true>::~ComputeResultantForceOnBoundary() =
      default;

#endif /* MFEM_USE_MPI */

  ComputeResultantForceOnBoundary<false>::ComputeResultantForceOnBoundary(
      NonLinearEvolutionProblemImplementation<false>& p,
      const Parameters& params)
      : ComputeResultantForceOnBoundaryCommon(
            getElementsDegreesOfFreedomOnBoundary<false>(
                p,
                getBoundaryIdentifier(throwing, p,
                                      validatedParameters(
                                          throwing, params,
                                          std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"}))),
            getBoundaryIdentifier(throwing, p,
                                  validatedParameters(
                                      throwing, params,
                                      std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"})),
            getBehaviourIntegratorsSelection(
                throwing,
                validatedParameters(throwing, params,
                                    std::vector<std::string>{
                                              "Boundary", "OutputFileName",
                                              "BehaviourIntegrator"}))) {
    const auto& f = get<std::string>(throwing, params, "OutputFileName");
    this->out.open(f);
    if (!this->out) {
      raise("can't open file '" + f + "'");
    }
    const auto fed = p.getFiniteElementDiscretization();
    writeOuputFileHeader(this->out, this->bid, getNumberOfComponents(fed));
  }  // end of ComputeResultantForceOnBoundary

  bool ComputeResultantForceOnBoundary<false>::executeInitialPostProcessing(
      Context&,
      NonLinearEvolutionProblemImplementation<false>&,
      const real) noexcept {
    return true;
  }  // end of executeInitialPostProcessing

  bool ComputeResultantForceOnBoundary<false>::execute(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<false>& p,
      const real t,
      const real dt) noexcept {
    mfem::Vector F;
    if (!computeResultantForceOnBoundary(ctx, F, p, this->elts_dofs,
                                         this->behaviour_integrators)) {
      return false;
    }
    writeResultantForce(this->out, F, t + dt);
    return true;
  }  // end of execute

  ComputeResultantForceOnBoundary<false>::~ComputeResultantForceOnBoundary() =
      default;

}  // end of namespace mfem_mgis
