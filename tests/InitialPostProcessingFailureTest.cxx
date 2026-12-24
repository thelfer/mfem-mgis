/*!
 * \file   tests/InitialPostProcessingFailureTest.cxx
 * \brief  Regression test for the A2 audit finding: a failure of the initial
 * post-processings must make every process return from `Simulation::run`
 * together.
 *
 * The failure of a post-processing may be detected by one process only (e.g.
 * a rank-local I/O failure). Synchronizing the value of the exit status and
 * then returning does not synchronize the branch: the failing process issues
 * its status reduction and returns, while the other processes continue into
 * the time loop and enter a different collective sequence, which desynchronises
 * the computation. The failure must therefore be reduced on every process
 * before the branch is taken.
 *
 * The test registers a post-processing whose initial post-processing fails on
 * the process 1 only (and on the unique process in sequential computations)
 * and checks that `Simulation::run` returns the unrecoverable error status on
 * every process. Note that only the initial post-processings failure site can
 * be exercised through the public API: there is no API to install a custom
 * time increment computer or convergence failure handler, see the A26 audit
 * finding.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 */

#include <cstdlib>
#include <memory>
#include <vector>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Simulation.hxx"
#include "MFEMMGIS/PostProcessing/NonLinearEvolutionProblemPostProcessingBase.hxx"
#include "UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  /*!
   * \brief an 8x8 unit square, partitioned over the processes in parallel
   * \tparam parallel: boolean stating if the computation is parallel
   * \return the mesh
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh() {
    auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] = (n == 1) || (x[0] < 0.5) ? 0 : 1;
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of buildMesh

  /*!
   * \brief a post-processing which fails when constructed with false
   * \tparam parallel: boolean stating if the computations are performed in
   * parallel
   */
  template <bool parallel>
  struct FailingPostProcessing final
      : mfem_mgis::NonLinearEvolutionProblemPostProcessingBase<parallel> {
    /*!
     * \brief constructor
     * \param[in] b: boolean stating if the initial post-processing succeeds
     */
    explicit FailingPostProcessing(const bool b) : success(b) {}
    //
    bool executeInitialPostProcessing(
        mfem_mgis::Context& ctx,
        mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& i,
        const mfem_mgis::real t) noexcept override {
      if (!mfem_mgis::NonLinearEvolutionProblemPostProcessingBase<
              parallel>::executeInitialPostProcessing(ctx, i, t)) {
        return false;
      }
      if (!this->success) {
        return ctx.registerErrorMessage("initial post-processing failed");
      }
      return true;
    }  // end of executeInitialPostProcessing
    bool execute(mfem_mgis::Context&,
                 mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>&,
                 const mfem_mgis::real,
                 const mfem_mgis::real) noexcept override {
      return true;
    }  // end of execute
    //! \brief destructor
    ~FailingPostProcessing() override = default;

   private:
    //! \brief boolean stating if the initial post-processing succeeds
    const bool success;
  };  // end of struct FailingPostProcessing

  /*!
   * \brief run a simulation whose initial post-processing fails on some
   * processes only and check that every process returns the unrecoverable
   * error status
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   * \return true on success
   */
  template <bool parallel>
  static bool execute(Context& ctx) {
    auto or_die = ctx.getFatalFailureHandler();
    auto ofed =
        construct<FiniteElementDiscretization>(
            ctx, buildMesh<parallel>(),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", 1},
                       {"UnknownsSize", 2}}) |
        or_die;
    auto oproblem =
        construct<NonLinearEvolutionProblem>(
            ctx, ofed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"Newton", Parameters{}}}}});
    if (isInvalid(oproblem)) {
      getErrorStream() << "the problem should be built\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    auto& problem = *oproblem;
    // the post-processing fails on the process 1 only when several processes
    // are used, so that the failure is asymmetric: on a single process it
    // fails, which checks the same return path
    auto success = false;
#ifdef MFEM_USE_MPI
    if (mfem::Mpi::WorldSize() > 1) {
      success = (getMPIRank(MPI_COMM_WORLD) == 0);
    }
#endif /* MFEM_USE_MPI */
    oproblem->template getImplementation<parallel>().addPostProcessing(
        ctx, std::make_unique<FailingPostProcessing<parallel>>(success)) |
        or_die;
    auto simulation = Simulation(ctx, problem, {0, 1});
    const auto [status, output] = simulation.run(ctx);
    std::ignore = output;
    if (status != ExitStatus::unrecoverableError) {
      getErrorStream() << "the simulation should return the unrecoverable "
                          "error status\n";
      return false;
    }
    return true;
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  mfem_mgis::initialize(argc, argv);
  auto success = true;
#ifdef MFEM_USE_MPI
  if (mfem::Mpi::WorldSize() > 1) {
    success = execute<true>(ctx);
  } else {
    success = execute<false>(ctx);
  }
#else
  success = execute<false>(ctx);
#endif /* MFEM_USE_MPI */
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main