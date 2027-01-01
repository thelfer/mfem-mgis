/*!
 * \file   tests/unit_tests/PerTimeStepPostProcessingTest.cxx
 * \brief  Regression test for the inverted post-processing guard of a
 * `PhysicalSystem` (audit finding H4).
 *
 * `PhysicalSystem::executePostProcessingTasks` must call the per-time-step
 * tasks of each registered post-processing once the initial tasks have been
 * called. The guard used to be inverted, so that, since the initial tasks are
 * always called before the time loop, every per-time-step post-processing
 * (`Curves`, `VTKExport`, …) was silently disabled after the initial call.
 *
 * The test registers a post-processing that counts the calls to its
 * `executePostProcessingTasks` method, calls the initial tasks (which set the
 * "already called" flag) and then the per-time-step tasks. The counter must
 * increase at every call.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */
#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cstdlib>
#include <iostream>
#include <tuple>
#include "mfem/general/optparser.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/LoopCouplingScheme.hxx"
#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/PostProcessing/AbstractPostProcessing.hxx"
#include "MFEMMGIS/PostProcessing/PostProcessingBase.hxx"

const char* mesh_file = nullptr;

namespace {

  //! \brief a post-processing that counts the calls to its per-time-step tasks
  struct CountingPostProcessing final : mfem_mgis::PostProcessingBase {
    //! \brief number of calls to executePostProcessingTasks
    mfem_mgis::size_type per_step_calls = 0;
    //! \brief constructor
    explicit CountingPostProcessing(mfem_mgis::PhysicalSystem& ps)
        : PostProcessingBase(ps, mfem_mgis::Parameters{}, true) {
    }  // end of CountingPostProcessing
    //! \return the name of the post-processing
    std::string getName() const noexcept override {
      return "CountingPostProcessing";
    }  // end of getName
    //! \brief counts the call and succeeds
    [[nodiscard]] bool executePostProcessingTasks(
        mgis::Context&, const mfem_mgis::TimeStep&,
        const bool) noexcept override {
      ++per_step_calls;
      return true;
    }  // end of executePostProcessingTasks
  };  // end of CountingPostProcessing

}  // end of anonymous namespace

struct PerTimeStepPostProcessingTest final : public tfel::tests::TestCase {
  PerTimeStepPostProcessingTest()
      : tfel::tests::TestCase("MFEMMGIS", "PerTimeStepPostProcessingTest") {
  }  // end of PerTimeStepPostProcessingTest
  tfel::tests::TestResult execute() override {
    this->test1();
    return this->result;
  }

 private:
  void test1() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto mesh = construct<MeshDiscretization>(
        ctx, Parameters{{"MeshFileName", mesh_file}, {"Parallel", false}});
    TFEL_TESTS_ASSERT(isValid(mesh));
    auto ps = construct<PhysicalSystem>(ctx, *mesh);
    TFEL_TESTS_ASSERT(isValid(ps));
    // a coupling scheme is required by the post-processing methods
    auto c = make_shared<LoopCouplingScheme>(
        ctx, ps->getFiniteElementSpacesManager(),
        Parameters{{"NumberOfIterations", 1}});
    TFEL_TESTS_ASSERT(isValid(c));
    TFEL_TESTS_ASSERT(ps->setCouplingScheme(ctx, c));
    // register the counting post-processing
    auto pp = make_shared<CountingPostProcessing>(ctx, *ps);
    TFEL_TESTS_ASSERT(ps->addPostProcessing(ctx, pp));
    // the initial tasks set the "already called" flag; its return value only
    // depends on the coupling scheme and is not checked here
    std::ignore = ps->executeInitialPostProcessingTasks(ctx, real{0});
    TFEL_TESTS_CHECK(pp->hasExecuteInitialPostProcessingTasksAlreadyBeenCalled(
        ));
    // the per-time-step tasks must now call the post-processing: this is the
    // guard that was inverted (H4)
    const TimeStep ts{.begin = real{0}, .end = real{1}, .dt = real{1}};
    std::ignore = ps->executePostProcessingTasks(ctx, ts, true);
    TFEL_TESTS_CHECK_EQUAL(pp->per_step_calls, size_type{1});
    // and it must be called at every time step, not only the first one
    std::ignore = ps->executePostProcessingTasks(ctx, ts, true);
    TFEL_TESTS_CHECK_EQUAL(pp->per_step_calls, size_type{2});
  }  // end of test1
};

TFEL_TESTS_GENERATE_PROXY(PerTimeStepPostProcessingTest,
                          "PerTimeStepPostProcessingTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.Parse();
  if (!args.Good()) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  if (mesh_file == nullptr) {
    mfem_mgis::getOutputStream() << "no mesh file specified\n";
    return EXIT_FAILURE;
  }
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("PerTimeStepPostProcessingTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main