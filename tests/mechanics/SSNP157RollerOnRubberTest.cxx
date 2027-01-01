/*!
 * \file   tests/mechanics/SSNP157RollerOnRubberTest.cxx
 * \brief  Steel roller on a rubber belt: NAFEMS contact benchmark 5 (R0094),
 * test case SSNP157 of Code_Aster (V6.03.157).
 *
 * The belt is a 300 x 20 mm rectangle in plane strain. The roller is a rigid
 * circle of radius 30 mm which touches the top surface of the belt at the
 * point `A` (60, 20). The belt is neo-Hookean: W = C10 (I1 - 3) with
 * C10 = 10 MPa, i.e. a shear modulus of 2 C10 = 20 MPa. The Poisson ratio is
 * 0.49 as in the Code_Aster model. The friction coefficient is 0.3 during the
 * whole computation.
 *
 * - stage 1: the roller is fixed, the bottom of the belt is pushed up by 3 mm
 *   and the right side is fixed horizontally;
 * - stage 2: the roller rotates clockwise by 360 degrees. The vertical
 *   displacement of the bottom is held, and the right side is released: the
 *   belt is only held by the friction and is free to move horizontally.
 *
 * The boundary conditions of a problem can not be removed, hence each stage
 * has its own problem. The behaviour is hyperelastic, so that the
 * displacements are the only state to be transferred.
 *
 * The reference is the horizontal displacement of `A` at the end,
 * -175 mm within 0.5%. It is the mean of the results of several codes. Without
 * any slip nor strain, the belt would move by the perimeter, 188.5 mm. The mesh
 * of Code_Aster has 120 x 10 quadrangles, with a reduced integration instead of
 * the FBar method. A coarser mesh, e.g. 60 x 5, gives a quick verification: the
 * error is then about 1%, hence a tolerance of 1.5%.
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <exception>
#include <memory>
#include <vector>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/vector.hpp"
#include "mfem/mesh/mesh.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"
#include "MFEMMGIS/Geometry.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  using namespace mfem_mgis;

  enum struct Stage { PRESSING, ROLLING };

  struct BeltParameters : unit_tests::TestParameters {
    //! \brief number of elements in the length and in the height of the belt
    int nx = 120;
    int ny = 10;
  };

  //! \brief mesh of the belt, whose boundaries are numbered by MFEM: bottom
  //! (1), right side (2), top (3) and left side (4)
  template <bool parallel>
  std::shared_ptr<Mesh<parallel>> buildMesh(const BeltParameters& parameters) {
    auto m = mfem::Mesh::MakeCartesian2D(parameters.nx, parameters.ny,
                                         mfem::Element::QUADRILATERAL, false,
                                         300, 20);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m);
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of buildMesh

  template <bool parallel>
  NonLinearEvolutionProblem buildProblem(Context& ctx,
                                         const BeltParameters& parameters,
                                         const Stage stage) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                          ctx, buildMesh<parallel>(parameters),
                          Parameters{{"FiniteElementFamily", "H1"},
                                     {"FiniteElementOrder", 2},
                                     {"UnknownsSize", 2}}) |
                      or_die;
    auto problem = construct<NonLinearEvolutionProblem>(
                       ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                   or_die;
    problem.addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library, parameters.behaviour,
        Parameters{{"Regularization", dict{{"FBar", dict{}}}}}) |
        or_die;
    auto& m = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 20.0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.49) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 1, 1,
                 [stage](const real t) {
                   return stage == Stage::PRESSING ? 3 * t : 3;
                 })) |
        or_die;
    if (stage == Stage::PRESSING) {
      problem.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   problem.getFiniteElementDiscretization(), 2, 0)) |
          or_die;
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(), std::vector<size_type>{3});
    contact->setStrategy(unit_tests::constraintStrategy(parameters));
    // the mortar discretization is selected by the
    // --contact-discretization option (issue #639): the node-to-segment
    // discretization is the default. The contact patch is curved, the roller
    // being a circle: the friction state converges on it in sequential
    // computations, see issue #553
    if (std::string_view{parameters.discretization} == "Mortar") {
      contact->setDiscretization("Mortar");
    }
    // the interior point resolutions of the Coulomb friction law (issue
    // #599): selected by the environment variables, as in
    // Cast3MCoulomb3DTest. MFEM_MGIS_IPM_FRICTION selects the friction-only
    // resolution of the extended coupled system (scope 1),
    // MFEM_MGIS_IPM_CONTACT the full contact-friction resolution by the
    // reduced SOCCP path following (scope 2). Both require the Lagrange
    // multipliers route, hence the guard on the enforcement strategy
    const auto is_elimination =
        unit_tests::constraintStrategy(parameters) == Strategy::Elimination;
    const bool ipm_contact =
        (getenv("MFEM_MGIS_IPM_CONTACT") != nullptr) && (!is_elimination);
    const bool ipm_friction =
        (getenv("MFEM_MGIS_IPM_FRICTION") != nullptr) && (!is_elimination);
    if (ipm_contact) {
      contact->setFrictionModel(
          ctx, dict{{"Coulomb",
                     dict{{"Method", "InteriorPointContact"},
                          {"FrictionCoefficient", 0.3}}}}) |
          or_die;
    } else if (ipm_friction) {
      contact->setFrictionModel(
          ctx, dict{{"Coulomb",
                     dict{{"Method", "InteriorPoint"},
                          {"FrictionCoefficient", 0.3}}}}) |
          or_die;
    } else {
      contact->setFrictionModel(
          ctx, dict{{"Coulomb", dict{{"FrictionCoefficient", 0.3}}}}) |
          or_die;
    }
    // the position of the circle is given in the frame of the body, whose
    // origin is the centre of the roller
    contact->defineRigidBody(
        ctx, std::make_unique<CircleRigidBody2D>(
                 makePoint<2>(0.0, 0.0), 30.0,
                 RigidBodyMotion2D(makePoint<2>(60.0, 50.0),
                                   makePoint<2>(0.0, 0.0), 0.0,
                                   stage == Stage::ROLLING ? -2 * M_PI : 0))) |
        or_die;
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    unit_tests::setLinearSolver(may_abort, ctx, problem, parameters);
    if (unit_tests::constraintStrategy(parameters) == Strategy::Elimination) {
      unit_tests::setEliminationLinearSolver(may_abort, ctx, problem,
                                             parameters);
    }
    // the absolute tolerance is a force, to be compared to the total force on
    // the roller, about 250 N/mm
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-6},
                                      {"AbsoluteTolerance", 1e-6},
                                      {"MaximumNumberOfIterations", 30}}) |
        or_die;
    return problem;
  }  // end of buildProblem

  bool solve(Context& ctx,
             NonLinearEvolutionProblem& problem,
             const size_type n) {
    const auto dt = real{1} / static_cast<real>(n);
    for (size_type i = 0; i != n; ++i) {
      if (!problem.solve(ctx, i * dt, dt)) {
        getErrorStream() << "SSNP157: no convergence at step " << i + 1 << "/"
                         << n << "\n"
                         << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | ctx.getFatalFailureHandler();
    }
    return true;
  }  // end of solve

  //! \return the horizontal displacement of the point A
  template <bool parallel>
  real getDisplacementOfA(NonLinearEvolutionProblem& problem) {
    auto& fespace =
        problem.getImplementation<parallel>().getFiniteElementSpace();
    auto x = GridFunction<parallel>(&fespace);
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& p, mfem::Vector& v) { v = p; });
    x.ProjectCoefficient(identity);
    auto positions = mfem::Vector{};
    x.GetTrueDofs(positions);
    const auto& u = problem.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
    // the unknowns are ordered by nodes: all the horizontal displacements,
    // then all the vertical ones
    const auto n = positions.Size() / 2;
    auto values = std::vector<real>{0, 0};  // sum of the values, count
    for (int i = 0; i != n; ++i) {
      if (std::hypot(positions(i) - 60, positions(n + i) - 20) < 1e-6) {
        values[0] += u(i);
        values[1] += 1;
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, values.data(), 2,
                    mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                    fespace.GetComm());
    }
#endif /* MFEM_USE_MPI */
    if (values[1] < 0.5) {
      mgis::raise("SSNP157: no node at the point A");
    }
    return values[0] / values[1];
  }  // end of getDisplacementOfA

  template <bool parallel>
  bool check(Context& ctx, const BeltParameters& parameters) {
    auto pressing = buildProblem<parallel>(ctx, parameters, Stage::PRESSING);
    const auto is_coarse = (parameters.nx < 120) || (parameters.ny < 10);
    if (!solve(ctx, pressing, is_coarse ? 30 : 60)) {
      return false;
    }
    auto rolling = buildProblem<parallel>(ctx, parameters, Stage::ROLLING);
    for (const auto s : {TimeStepStage::BEGINNING_OF_TIME_STEP,
                         TimeStepStage::END_OF_TIME_STEP}) {
      rolling.getUnknowns(s) =
          pressing.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
    }
    if (!solve(ctx, rolling, is_coarse ? 60 : 240)) {
      return false;
    }
    constexpr auto reference = real{-175};
    const auto tolerance = is_coarse ? 0.015 : 0.005;
    const auto dx = getDisplacementOfA<parallel>(rolling);
    const auto error = std::abs(dx / reference - 1);
    getOutputStream() << "SSNP157: DX(A) = " << dx << " mm, reference "
                      << reference << " mm, relative error " << error
                      << " (tolerance " << tolerance << ")\n";
    return error < tolerance;
  }  // end of check

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = Context{};
  auto parameters = BeltParameters{};
  auto success = false;
  initialize(argc, argv);
  // the exceptions are reported before MPI is finalized
  try {
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&parameters.library, "-l", "--library", "Material library.");
    args.AddOption(&parameters.behaviour, "-b", "--behaviour",
                   "Name of the behaviour.");
    args.AddOption(&parameters.linearsolver, "-ls", "--linearsolver",
                   "identifier of the linear solver.");
    args.AddOption(&parameters.constraint_strategy, "-cs",
                   "--constraint-strategy",
                   "enforcement strategy of the contact.");
    args.AddOption(&parameters.discretization, "-d", "--contact-discretization",
                   "contact discretization of the contact constraint: "
                   "NodeToSegment or Mortar.");
    args.AddOption(&parameters.parallel, "-p", "--parallel",
                   "choose between serial (-p 0) and parallel (-p 1).");
    args.AddOption(&parameters.nx, "-nx", "--length-elements",
                   "number of elements in the length of the belt.");
    args.AddOption(&parameters.ny, "-ny", "--height-elements",
                   "number of elements in the height of the belt.");
    args.Parse();
    if ((!args.Good()) || (parameters.library == nullptr) ||
        (parameters.behaviour == nullptr)) {
      args.PrintUsage(getOutputStream());
      mgis::raise("SSNP157: invalid command line");
    }
    if (parameters.parallel == 1) {
#ifdef MFEM_USE_MPI
      success = check<true>(ctx, parameters);
#else
      getErrorStream() << "parallel computations are not available\n";
#endif
    } else {
      success = check<false>(ctx, parameters);
    }
  } catch (std::exception& e) {
    getErrorStream() << e.what() << "\n";
  }
  finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
