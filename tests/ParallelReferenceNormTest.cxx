/*!
 * \file   tests/ParallelReferenceNormTest.cxx
 * \brief  Guards the invariant that the residual norm feeding the reference
 * norm of the resolution is the same on all the processes in parallel
 * computations.
 *
 * The reference norm drives the convergence criteria, the active-set release
 * tolerance and the multiplier residual gate: if it were process-local, the
 * convergence verdicts could diverge across processes and fork the non linear
 * solver. The invariant is currently granted by the parallel iterative
 * solver of MFEM, whose inner product is reduced over the processes (the
 * parallel constructor of `mfem::IterativeSolver` sets the global inner
 * product): the test pins this behaviour against regressions.
 *
 * The test loads a mesh partitioned so that one process owns most of the
 * elements, applies a pressure load concentrated on the boundary owned by
 * that process and solves one time step with the default prediction strategy:
 * the residual is concentrated on one process, so a local norm would differ
 * dramatically from one process to the other. The reported reference norm
 * must be the same on all the processes.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  /*!
   * \brief an 8x8 mesh read from a file, partitioned so that the process 0
   * owns the elements whose centre lies left of x = 0.25 and the other
   * processes share the remaining ones: the partitioning is deliberately
   * unbalanced, so that the local residual norms differ from one process to
   * the other when the load is applied
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] mesh_file: mesh file
   * \return the mesh
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(const std::string& mesh_file) {
    auto m = mfem::Mesh(mesh_file);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] = (n == 1)
                           ? 0
                           : ((x[0] < 0.25)
                                  ? 0
                                  : 1 + static_cast<int>(
                                            (n - 2) * ((x[0] - 0.25) / 0.75)));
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
   * \brief solve one time step of a loaded linear elasticity problem with the
   * default prediction strategy and check that the reference norm of the
   * resolution is the same on all the processes
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  template <bool parallel>
  static bool execute(Context& ctx, const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto ofed =
        construct<FiniteElementDiscretization>(
            ctx, buildMesh<parallel>(parameters.mesh_file),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", parameters.order},
                       {"UnknownsSize", 2}}) |
        or_die;
    auto oproblem =
        construct<NonLinearEvolutionProblem>(
            ctx, ofed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"Newton", Parameters{}}}}}) |
        or_die;
    auto& problem = oproblem;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.0) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the left boundary is clamped
    for (const size_type i : {0, 1}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // a pressure ramping with time is applied on the right boundary (attribute
    // 3), which the unbalanced partitioning assigns almost entirely to the
    // process 1: the local residual norms used to differ dramatically
    problem.addBoundaryCondition(
        ctx,
        make_unique<UniformImposedPressureBoundaryCondition>(
            ctx, problem.getFiniteElementDiscretization(), 3,
            [](const real t) noexcept { return t; }, true)) |
        or_die;
    setLinearSolver(may_abort, ctx, problem, parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    // the default prediction strategy is used: the reference norm of the
    // resolution is set by the non linear solver from the residual evaluated
    // the default prediction strategy is used: the reference norm of the
    // resolution is set by the non linear solver from the residual evaluated
    // at the initial guess
    const auto r = problem.solve(ctx, real{0}, real{1});
    if (!r.status) {
      getErrorStream() << "the resolution should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    if (!(r.initial_residual_norm > real{})) {
      getErrorStream() << "the reference norm should be positive (value: "
                       << r.initial_residual_norm << ")\n";
      return false;
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the reference norm must be the same on all the processes
      const auto n = mfem::Mpi::WorldSize();
      auto norms = std::vector<real>(n);
      MPI_Allgather(&r.initial_residual_norm, 1,
                    mfem::MPITypeMap<real>::mpi_type, norms.data(), 1,
                    mfem::MPITypeMap<real>::mpi_type, MPI_COMM_WORLD);
      for (size_type i = 0; i != n; ++i) {
        if (norms[i] != norms[0]) {
          getErrorStream() << "the reference norm differs across the "
                              "processes (process 0: "
                           << norms[0] << ", process " << i << ": " << norms[i]
                           << ")\n";
          return false;
        }
      }
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    success = execute<true>(ctx, parameters);
#else
    success = false;
#endif /* MFEM_USE_MPI */
  } else {
    success = execute<false>(ctx, parameters);
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main