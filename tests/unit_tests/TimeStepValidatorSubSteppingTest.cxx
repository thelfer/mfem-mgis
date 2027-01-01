/*!
 * \file   tests/unit_tests/TimeStepValidatorSubSteppingTest.cxx
 * \brief  Regression test for the M5 audit finding: a time step rejected by an
 * external validator without a recommended increment is halved instead of
 * aborting the simulation.
 *
 * The default value of `AbstractTimeStepValidator::Result::recommendedTimeIncrement`
 * is `real::max()`. An external validator that rejects a time step without
 * setting a recommendation used to make `prepareSubStepping` fail its
 * "proposal greater than the previous one" check, aborting the computation with
 * an unrecoverable error instead of retrying with a halved increment. The
 * recommendation is now ignored when it is not positive or greater than the
 * failed time step, and the time step is halved.
 *
 * The test registers a validator which rejects the first validation without a
 * recommendation and accepts the following ones: the simulation must complete
 * (the first time step is halved and the remaining ones are accepted). Without
 * the fix, the simulation aborts with an unrecoverable error.
 *
 * \date   24/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <limits>
#include <cstdlib>
#include <iostream>
#include <utility>
#include "mfem/general/optparser.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/ModelBase.hxx"
#include "MFEMMGIS/LoopCouplingScheme.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/Simulation.hxx"

const char* mesh_file = nullptr;

//! \brief a model whose time steps converge
struct ConvergingModel final : public mfem_mgis::ModelBase {
  ConvergingModel(
      mfem_mgis::Context& ctx,
      const mfem_mgis::FiniteElementSpacesManager& manager) noexcept
      : ModelBase(ctx, manager) {}
  std::string getName() const noexcept override { return "ConvergingModel"; }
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
    return ModelBase::computeNextState(ctx, ts);
  }

 protected:
  using mfem_mgis::ModelBase::addPostProcessing;
};

struct TimeStepValidatorSubSteppingTest final : public tfel::tests::TestCase {
  TimeStepValidatorSubSteppingTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "TimeStepValidatorSubSteppingTest") {
  }  // end of TimeStepValidatorSubSteppingTest
  tfel::tests::TestResult execute() override {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto mesh = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshFileName", mesh_file}, {"Parallel", false}});
    TFEL_TESTS_ASSERT(isValid(mesh));
    auto ps = construct<PhysicalSystem>(ctx, *mesh);
    TFEL_TESTS_ASSERT(isValid(ps));
    auto c = make_shared<LoopCouplingScheme>(
        ctx, ps->getFiniteElementSpacesManager(),
        Parameters{{"NumberOfIterations", 1}});
    TFEL_TESTS_ASSERT(isValid(c));
    TFEL_TESTS_ASSERT(
        c->addModel(ctx,
                    std::make_shared<ConvergingModel>(
                        ctx, ps->getFiniteElementSpacesManager())));
    TFEL_TESTS_ASSERT(ps->setCouplingScheme(ctx, c));
    auto s = construct<Simulation>(
        ctx, *ps, Parameters{{"Times", std::vector<Parameter>{0., 1.}}});
    TFEL_TESTS_ASSERT(isValid(s));
    // the first validation rejects the time step without recommending an
    // increment (the default value is real::max()): the time step shall be
    // halved, see the M5 audit finding. The following validations accept the
    // time step
    auto n = 0;
    s->addTimeStepValidator([&n]() {
      if (n++ == 0) {
        return std::pair<bool, real>{false, std::numeric_limits<real>::max()};
      }
      return std::pair<bool, real>{true, real{}};
    });
    // the simulation must complete: the first time step is halved and the
    // remaining ones are accepted
    TFEL_TESTS_CHECK(s->run(ctx).first.shallContinue());
    this->checkMaximalTimeIncrement(ctx, *ps);
    return this->result;
  }  // end of execute

 private:
  /*!
   * \brief check that the temporal sequences are divided in time steps which do
   * not exceed the maximal time increment. The round-off errors shall not add a
   * time step, whose size would be a round-off error, at the end of a sequence
   * \param[in, out] ctx: execution context
   * \param[in] ps: physical system
   */
  void checkMaximalTimeIncrement(mfem_mgis::Context& ctx,
                                 mfem_mgis::PhysicalSystem& ps) {
    using namespace mfem_mgis;
    struct TemporalSequence {
      std::vector<Parameter> times;
      real maximal_time_increment;
      int number_of_time_steps;
    };
    for (const auto& [times, dt_max, expected] :
         {TemporalSequence{{0., 1., 2., 3.}, 0.01, 300},
          // the time steps are balanced: an additional one is required
          TemporalSequence{{0., 1.004}, 0.2, 6}}) {
      // the minimal time increment makes the simulation fail if a time step is
      // too small
      auto s = construct<Simulation>(
          ctx, ps,
          Parameters{{"Times", times},
                     {"MaximalTimeIncrement", dt_max},
                     {"MinimalTimeIncrement", dt_max / 10}});
      TFEL_TESTS_ASSERT(isValid(s));
      auto n = 0;
      s->addTimeStepValidator([&n]() {
        ++n;
        return std::pair<bool, real>{true, real{}};
      });
      TFEL_TESTS_CHECK(s->run(ctx).first.shallContinue());
      TFEL_TESTS_CHECK_EQUAL(n, expected);
      std::ignore = ctx.getErrorMessage();
    }
  }  // end of checkMaximalTimeIncrement
};  // end of struct TimeStepValidatorSubSteppingTest

TFEL_TESTS_GENERATE_PROXY(TimeStepValidatorSubSteppingTest,
                          "TimeStepValidatorSubSteppingTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  if (mesh_file == nullptr) {
    mfem_mgis::getOutputStream() << "no mesh file specified\n";
    return EXIT_FAILURE;
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("TimeStepValidatorSubSteppingTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main