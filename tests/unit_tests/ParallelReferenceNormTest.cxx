/*!
 * \file   tests/unit_tests/ParallelReferenceNormTest.cxx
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
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief test parameters, filled by main
mfem_mgis::unit_tests::TestParameters test_parameters;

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
static std::shared_ptr<mfem_mgis::Mesh<parallel>> buildMesh(
    const std::string& mesh_file) {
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
                                : 1 + static_cast<int>((n - 2) *
                                                       ((x[0] - 0.25) / 0.75)));
    }
    return std::make_shared<mfem_mgis::Mesh<true>>(MPI_COMM_WORLD, m,
                                                   partition.GetData());
  } else {
    return std::make_shared<mfem_mgis::Mesh<false>>(m);
  }
#else  /* MFEM_USE_MPI */
  (void)parallel;
  return std::make_shared<mfem_mgis::Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
}  // end of buildMesh

struct ParallelReferenceNormTest final : public tfel::tests::TestCase {
  ParallelReferenceNormTest()
      : tfel::tests::TestCase("MFEMMGIS", "ParallelReferenceNormTest") {
  }  // end of ParallelReferenceNormTest
  tfel::tests::TestResult execute() override {
    auto ctx = mgis::Context{};
#ifdef MFEM_USE_MPI
    if (test_parameters.parallel != 0) {
      return this->run<true>(ctx);
    }
#endif /* MFEM_USE_MPI */
    return this->run<false>(ctx);
  }  // end of execute

 private:
  /*!
   * \brief solve one time step of a loaded linear elasticity problem with the
   * default prediction strategy and check that the reference norm of the
   * resolution is the same on all the processes
   * \tparam parallel: boolean stating if the computation is parallel
   * \return the test result
   */
  template <bool parallel>
  tfel::tests::TestResult run(mgis::Context& ctx);
};  // end of struct ParallelReferenceNormTest

template <bool parallel>
tfel::tests::TestResult ParallelReferenceNormTest::run(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto ofed = construct<FiniteElementDiscretization>(
      ctx, buildMesh<parallel>(test_parameters.mesh_file),
      Parameters{{"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", test_parameters.order},
                 {"UnknownsSize", 2}});
  TFEL_TESTS_ASSERT(isValid(ofed));
  auto oproblem = construct<NonLinearEvolutionProblem>(
      ctx, *ofed,
      Parameters{{"Hypothesis", "PlaneStrain"},
                 {"NonLinearSolver", Parameters{{"Newton", Parameters{}}}}});
  TFEL_TESTS_ASSERT(isValid(oproblem));
  auto& problem = *oproblem;
  TFEL_TESTS_ASSERT(isValid(problem.addBehaviourIntegrator(
      ctx, "Mechanics", 1, test_parameters.library,
      test_parameters.behaviour)));
  auto material = problem.getMaterial(ctx, 1, 0);
  TFEL_TESTS_ASSERT(isValid(material));
  for (auto* const s : {&material->s0, &material->s1}) {
    for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
      TFEL_TESTS_CHECK(mgis::behaviour::setMaterialProperty(ctx, *s, n,
                                                            1.0));
    }
    TFEL_TESTS_CHECK(mgis::behaviour::setExternalStateVariable(ctx, *s,
                                                               "Temperature",
                                                               293.15));
  }
  // the left boundary is clamped
  for (const size_type i : {0, 1}) {
    TFEL_TESTS_ASSERT(problem.addUniformDirichletBoundaryCondition(
        ctx, Parameters{{"Boundary", 1}, {"Component", i}}));
  }
  // a pressure ramping with time is applied on the right boundary (attribute
  // 3), which the unbalanced partitioning assigns almost entirely to the
  // process 1: the local residual norms used to differ dramatically
  TFEL_TESTS_ASSERT(problem.addBoundaryCondition(
      ctx, make_unique<UniformImposedPressureBoundaryCondition>(
              ctx, problem.getFiniteElementDiscretization(), 3,
              [](const real t) noexcept { return t; }, true)));
  unit_tests::setLinearSolver(may_abort, ctx, problem, test_parameters);
  TFEL_TESTS_ASSERT(problem.setSolverParameters(
      ctx, {{"VerbosityLevel", 0},
            {"RelativeTolerance", 1e-10},
            {"AbsoluteTolerance", 1e-14},
            {"MaximumNumberOfIterations", 50}}));
  // the default prediction strategy is used: the reference norm of the
  // resolution is set by the non linear solver from the residual evaluated
  // at the initial guess
  const auto r = problem.solve(ctx, real{0}, real{1});
  TFEL_TESTS_ASSERT(r.status);
  TFEL_TESTS_CHECK(r.initial_residual_norm > real{});
#ifdef MFEM_USE_MPI
  if constexpr (parallel) {
    // the reference norm must be the same on all the processes
    const auto n = mfem::Mpi::WorldSize();
    auto norms = std::vector<real>(n);
    MPI_Allgather(&r.initial_residual_norm, 1,
                  mfem::MPITypeMap<real>::mpi_type, norms.data(), 1,
                  mfem::MPITypeMap<real>::mpi_type, MPI_COMM_WORLD);
    auto same = true;
    for (size_type i = 0; i != n; ++i) {
      same = same && (norms[i] == norms[0]);
    }
    TFEL_TESTS_CHECK(same);
  }
#endif /* MFEM_USE_MPI */
  return this->result;
}  // end of run

TFEL_TESTS_GENERATE_PROXY(ParallelReferenceNormTest,
                          "ParallelReferenceNormTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem_mgis::unit_tests::parseCommandLineOptions(test_parameters, argc,
                                                 argv);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
#ifdef MFEM_USE_MPI
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    m.addTestOutput(std::cout);
    m.addXMLTestOutput("ParallelReferenceNormTest.xml");
  }
#else
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("ParallelReferenceNormTest.xml");
#endif /* MFEM_USE_MPI */
  //
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main