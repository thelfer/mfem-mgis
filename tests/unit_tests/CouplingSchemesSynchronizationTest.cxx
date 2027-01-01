/*!
 * \file   tests/unit_tests/CouplingSchemesSynchronizationTest.cxx
 * \brief  This file checks that the processes of a parallel computation take
 * the same decisions in the coupling schemes: an item which fails on one
 * process only, or a convergence criterion which compares local values, must
 * not lead the processes to call a different number of items, as those calls
 * may be collective.
 * \date   30/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <string_view>
#include <type_traits>
#include "mfem/general/optparser.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/ModelBase.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/LoopCouplingScheme.hxx"
#include "MFEMMGIS/IterativeCouplingScheme.hxx"
#include "MFEMMGIS/AbstractCouplingSchemeConvergenceCriterion.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"


//! \return the rank of the current process
[[nodiscard]] static int getRank() noexcept {
  int rank = 0;
#ifdef MFEM_USE_MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif /* MFEM_USE_MPI */
  return rank;
}  // end of getRank

/*!
 * \return true if a value is the same on every process
 * \param[in] v: value
 */
[[nodiscard]] static bool isSameOnAllProcesses(const int v) noexcept {
#ifdef MFEM_USE_MPI
  int bounds[2] = {v, -v};
  MPI_Allreduce(MPI_IN_PLACE, bounds, 2, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return bounds[0] == -bounds[1];
#else  /* MFEM_USE_MPI */
  static_cast<void>(v);
  return true;
#endif /* MFEM_USE_MPI */
}  // end of isSameOnAllProcesses

//! \brief a model which counts its calls and which may fail on one process
struct CountingModel final : public mfem_mgis::ModelBase {
  /*!
   * \brief constructor
   * \param[in, out] ctx: execution context
   * \param[in] manager: finite element spaces manager
   * \param[in] r: rank of the process on which the model fails, if any
   */
  CountingModel(mfem_mgis::Context& ctx,
                const mfem_mgis::FiniteElementSpacesManager& manager,
                const std::optional<int> r) noexcept
      : ModelBase(ctx, manager), failing_rank(r) {}
  std::string getName() const noexcept override { return "CountingModel"; }
  bool addPostProcessing(mfem_mgis::Context& ctx,
                         std::string_view,
                         const mfem_mgis::Parameters&) noexcept override {
    return ctx.registerErrorMessage("no post-processing available");
  }
  std::vector<std::string> getAvailablePostProcessings()
      const noexcept override {
    return {};
  }
  std::pair<mfem_mgis::ExitStatus,
            std::optional<mfem_mgis::ComputeNextStateOutput>>
  computeNextState(mfem_mgis::Context& ctx,
                   const mfem_mgis::TimeStep& ts) noexcept override {
    ++(this->number_of_calls);
    if (this->failing_rank == getRank()) {
      std::ignore = ctx.registerErrorMessage("failure on one process");
      return {mfem_mgis::ExitStatus::recoverableError, {}};
    }
    return ModelBase::computeNextState(ctx, ts);
  }
  //! \brief number of calls to `computeNextState`
  int number_of_calls = 0;

 protected:
  using mfem_mgis::ModelBase::addPostProcessing;

 private:
  //! \brief rank of the process on which the model fails, if any
  std::optional<int> failing_rank;
};

//! \brief a criterion satisfied after a number of iterations which depends on
//! the process
struct LocalConvergenceCriterion final
    : public mfem_mgis::AbstractCouplingSchemeConvergenceCriterion {
  bool performInitializationTaksAtTheBeginningOfTheTimeStep(
      mfem_mgis::Context&, const mfem_mgis::TimeStep&) noexcept override {
    return true;
  }
  std::optional<bool> check(
      mfem_mgis::Context&,
      const mfem_mgis::ComputeNextStateOutput&) const noexcept override {
    ++(this->number_of_calls);
    return this->number_of_calls > 2 * getRank() + 1;
  }
  bool update(mfem_mgis::Context&) noexcept override { return true; }
  bool revert(mfem_mgis::Context&) noexcept override { return true; }

 private:
  //! \brief number of calls to `check`
  mutable int number_of_calls = 0;
};

struct CouplingSchemesSynchronizationTest final : public tfel::tests::TestCase {
  CouplingSchemesSynchronizationTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "CouplingSchemesSynchronizationTest") {
  }  // end of CouplingSchemesSynchronizationTest
  tfel::tests::TestResult execute() override {
    using namespace mfem_mgis;
    this->checkFailureOnOneProcess<LoopCouplingScheme>();
    this->checkFailureOnOneProcess<IterativeCouplingScheme>();
    this->checkLocalConvergenceCriterion();
    this->checkSequentialMeshDiscretization();
    return this->result;
  }

 private:
  /*!
   * \brief check that an item is not called by some processes only if the
   * previous one failed on one process
   * \tparam CouplingSchemeType: type of the coupling scheme
   */
  template <typename CouplingSchemeType>
  void checkFailureOnOneProcess() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ps = this->buildPhysicalSystem(ctx, true);
    const auto manager = ps->getFiniteElementSpacesManager();
    auto c = make_shared<CouplingSchemeType>(ctx, manager);
    TFEL_TESTS_ASSERT(isValid(c));
    auto m1 = std::make_shared<CountingModel>(ctx, manager, 0);
    auto m2 = std::make_shared<CountingModel>(ctx, manager, std::nullopt);
    TFEL_TESTS_ASSERT(c->addModel(ctx, m1));
    TFEL_TESTS_ASSERT(c->addModel(ctx, m2));
    if constexpr (std::is_same_v<CouplingSchemeType, IterativeCouplingScheme>) {
      TFEL_TESTS_ASSERT(c->addConvergenceCriterion(
          ctx, std::make_shared<LocalConvergenceCriterion>()));
    }
    const auto r =
        c->computeNextState(ctx, TimeStep{.begin = 0, .end = 1, .dt = 1});
    TFEL_TESTS_CHECK(r.first == ExitStatus::recoverableError);
    TFEL_TESTS_CHECK_EQUAL(m1->number_of_calls, 1);
    TFEL_TESTS_CHECK(isSameOnAllProcesses(m2->number_of_calls));
  }  // end of checkFailureOnOneProcess
  //! \brief check that the processes do the same number of iterations
  void checkLocalConvergenceCriterion() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ps = this->buildPhysicalSystem(ctx, true);
    const auto manager = ps->getFiniteElementSpacesManager();
    auto c = make_shared<IterativeCouplingScheme>(ctx, manager);
    TFEL_TESTS_ASSERT(isValid(c));
    TFEL_TESTS_ASSERT(c->setMaximumNumberOfIterations(ctx, 20));
    auto m = std::make_shared<CountingModel>(ctx, manager, std::nullopt);
    TFEL_TESTS_ASSERT(c->addModel(ctx, m));
    TFEL_TESTS_ASSERT(c->addConvergenceCriterion(
        ctx, std::make_shared<LocalConvergenceCriterion>()));
    const auto r =
        c->computeNextState(ctx, TimeStep{.begin = 0, .end = 1, .dt = 1});
    TFEL_TESTS_CHECK(r.first == ExitStatus::success);
    TFEL_TESTS_CHECK(isSameOnAllProcesses(m->number_of_calls));
  }  // end of checkLocalConvergenceCriterion
  //! \brief check that a sequential discretization does not involve the other
  //! processes
  void checkSequentialMeshDiscretization() {
#ifdef MFEM_USE_MPI
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ps = this->buildPhysicalSystem(ctx, false);
    int size = 0;
    MPI_Comm_size(getMPICommunicator(ps->getMeshDiscretization()), &size);
    TFEL_TESTS_CHECK_EQUAL(size, 1);
#endif /* MFEM_USE_MPI */
  }  // end of checkSequentialMeshDiscretization
  /*!
   * \return a physical system
   * \param[in, out] ctx: execution context
   * \param[in] parallel: true if a parallel computation is described
   */
  std::unique_ptr<mfem_mgis::PhysicalSystem> buildPhysicalSystem(
      mfem_mgis::Context& ctx, const bool parallel) {
    using namespace mfem_mgis;
    auto mesh = construct<MeshDiscretization>(
        ctx, Parameters {{"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {30, 30})}, {"Parallel", parallel}});
    TFEL_TESTS_ASSERT(isValid(mesh));
    auto ps = make_unique<PhysicalSystem>(ctx, *mesh);
    TFEL_TESTS_ASSERT(isValid(ps));
    return ps;
  }  // end of buildPhysicalSystem
};

TFEL_TESTS_GENERATE_PROXY(CouplingSchemesSynchronizationTest,
                          "CouplingSchemesSynchronizationTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem::OptionsParser args(argc, argv);
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("CouplingSchemesSynchronizationTest-" +
                     std::to_string(getRank()) + ".xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
