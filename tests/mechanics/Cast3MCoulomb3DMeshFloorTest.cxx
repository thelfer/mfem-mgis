/*!
 * \file   tests/mechanics/Cast3MCoulomb3DMeshFloorTest.cxx
 * \brief  Reproduction of the Cast3M test case Coulomb3D with a rigid floor
 * built from the boundary of a mesh (issue #587): a three dimensional block
 * in unilateral contact with Coulomb friction on a rigid floor, pressed onto
 * the floor and then sheared.
 *
 * The problem is the one of Cast3MCoulomb3DTest, with the analytic floor
 * defined by the implicit surface `f(x, y, z, t) = z` replaced by the rigid
 * body built from the boundary of a mesh: the floor is the thin slab
 * [-6, 6] x [-1, 11] x [-0.1, 0] of the body frame, a grid of trilinear
 * hexahedra whose top face reads `z = 0` with the upward normal (0, 0, 1),
 * exactly like the analytic plane. The slab extends beyond the footprint of
 * the block [-5, 5] x [0, 10] and beyond the sliding of its bottom face
 * (+0.6 in x), so that the contacted nodes never reach the edges of the
 * floor: the contact lies within the top facets, where the Hessian of the
 * signed distance vanishes and the consistent linearization of the contact
 * constraint is exact.
 *
 * The floor being planar, the contact geometry is the one of the analytic
 * test case and the reactions must match the ones recorded from Cast3M with
 * castem24 within the same tolerances: at the end of the loading,
 * `FX = -10.5788`, `FY = -2.2881e-4` and `FZ = 53.0177` on the contact
 * surface. The invariants of the Cast3M test case are checked as well: the
 * contact is not transverse, the Coulomb law is satisfied at the nodes which
 * stick and sliding occurs. See Cast3MCoulomb3DTest for the full description
 * of the test case.
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/hexahedron.hpp>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief build the mesh of the rigid floor: the thin slab
   * [-6, 6] x [-1, 11] x [-0.1, 0], a 12 x 12 x 1 grid of trilinear
   * hexahedra whose top face reads z = 0. The hexahedra are positively
   * oriented, hence the normals of the extracted boundary facets point
   * outward: the normal of the top face, which carries the contact, is
   * (0, 0, 1).
   * \param[in] second_order: if true, the mesh is refined to second order
   * (issue #604): the midside nodes sit at the edge midpoints, hence every
   * face of the slab remains planar and the top face reads z = 0 as a
   * biquadratic patch: the parabolic degeneracy to the straight line keeps
   * the contact geometry, and therefore the reactions, of issue #587
   * \return the floor mesh
   */
  mfem::Mesh buildFloorMesh(const bool second_order) {
    // the grid is 13 x 13 x 2 nodes, 12 x 12 x 1 hexahedra
    constexpr const int nx = 12;
    constexpr const int ny = 12;
    mfem::Mesh mesh(3, (nx + 1) * (ny + 1) * 2, nx * ny, 0, 3);
    const auto vertex = [&](const int i, const int j, const int k) {
      return k * (nx + 1) * (ny + 1) + j * (nx + 1) + i;
    };
    for (int k = 0; k != 2; ++k) {
      // the z coordinates are exact: -0.1 at the bottom, 0.0 at the top
      const auto z = (k == 0) ? mfem::real_t{-0.1} : mfem::real_t{0.0};
      for (int j = 0; j != ny + 1; ++j) {
        for (int i = 0; i != nx + 1; ++i) {
          mesh.AddVertex(-6.0 + i, -1.0 + j, z);
        }
      }
    }
    // MFEM hexahedron node ordering: (0,0,0), (1,0,0), (1,1,0), (0,1,0),
    // (0,0,1), (1,0,1), (1,1,1), (0,1,1): the bottom face (z = -0.1) is
    // oriented counter-clockwise seen from above and the top face (z = 0)
    // lies above it, hence the hexahedra are positively oriented
    for (int j = 0; j != ny; ++j) {
      for (int i = 0; i != nx; ++i) {
        mesh.AddElement(new mfem::Hexahedron(
            vertex(i, j, 0), vertex(i + 1, j, 0), vertex(i + 1, j + 1, 0),
            vertex(i, j + 1, 0), vertex(i, j, 1), vertex(i + 1, j, 1),
            vertex(i + 1, j + 1, 1), vertex(i, j + 1, 1), 1));
      }
    }
    mesh.FinalizeTopology();
    if (second_order) {
      // second order: the midside nodes sit at the edge midpoints, hence
      // every face of the slab remains planar
      mesh.SetCurvature(2, false, 3, mfem::Ordering::byVDIM);
    }
    return mesh;
  }  // end of buildFloorMesh

  template <bool parallel>
  int run(mgis::Context& ctx,
          const mfem_mgis::unit_tests::TestParameters& parameters,
          const bool second_order) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{3};
    auto success = true;
    // material: the linear elasticity of the Cast3M test case
    // (E = 1.0e1, nu = 0.32)
    constexpr const auto young = mfem_mgis::real(1.0e1);
    constexpr const auto poisson = mfem_mgis::real(0.32);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // friction coefficient of the Cast3M test case (MU = 0.2), as in the
    // other friction tests of this suite
    constexpr const auto mu_f = mfem_mgis::real(0.2);
    // loading of the Cast3M test case: the vertical displacement is ramped
    // to -0.5 over [0, 1] and held (EV1), the horizontal displacement is
    // ramped to +0.6 over [1, 2] (EV2)
    constexpr const auto u_z_final = mfem_mgis::real(-0.5);
    constexpr const auto u_x_final = mfem_mgis::real(0.6);
    const auto ramp_z = [](const mfem_mgis::real t) noexcept {
      return u_z_final *
             std::min(std::max(t, mfem_mgis::real{0.0}), mfem_mgis::real{1.0});
    };
    const auto ramp_x = [](const mfem_mgis::real t) noexcept {
      return u_x_final * std::min(std::max(t - 1.0, mfem_mgis::real{0.0}),
                                  mfem_mgis::real{1.0});
    };
    // time loop: [0, 2] is covered by the 8 time steps of the Cast3M test
    // case, which PASAPAS sub-iterates. The number of steps can be changed
    // with the --number-of-steps option: a non positive value lets the test
    // use this default
    constexpr const auto total_time = mfem_mgis::real{2.0};
    const auto nbsteps =
        parameters.number_of_steps > 0
            ? static_cast<mfem_mgis::size_type>(parameters.number_of_steps)
            : mfem_mgis::size_type{8};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(3, {10.0, 10.0, 8.0}, {0.0, 5.0, 4.1}, {17, 17, 17})},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", 1},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "Tridimensional"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", parallel}}) |
        or_die;
    // material
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary conditions: the three components of the displacement are
    // prescribed on the top face (attribute 6), as the CL2, CL3 and CL4
    // blocks of the Cast3M test case completed by the DCL2 and DCL4
    // displacements
    problem.addBoundaryCondition(
        ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 6, 0, ramp_x)) |
        or_die;
    problem.addBoundaryCondition(
        ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 6, 1)) |
        or_die;
    problem.addBoundaryCondition(
        ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 6, 2, ramp_z)) |
        or_die;
    // the bottom face (attribute 1) lies on the rigid floor built from the
    // boundary of a mesh: the top face of the slab built by buildFloorMesh,
    // which reads z = 0 with the upward normal (0, 0, 1), exactly like the
    // analytic plane of Cast3MCoulomb3DTest. The body is fixed: it carries
    // no motion
    auto contact = std::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(),
        std::vector<mfem_mgis::size_type>{1});
    const auto is_elimination =
        std::string_view{parameters.constraint_strategy} == "Elimination";
    if (is_elimination) {
      contact->setStrategySpecifications(mfem_mgis::StrategySpecifications{
          .strategy = mfem_mgis::Strategy::Elimination,
          .method =
              mfem_mgis::defaultMethodOf(mfem_mgis::Strategy::Elimination),
          .method_parameters = mfem_mgis::Parameters{}});
    } else {
      contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    }
    contact->setFrictionModel(
        ctx, mfem_mgis::dict{{"Coulomb",
                              mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                              {"FrictionCoefficient", mu_f}}}}) |
        or_die;
    auto floor_mesh = buildFloorMesh(second_order);
    mfem_mgis::getOutputStream()
        << "rigid floor: " << (second_order ? "second-order" : "first-order")
        << " slab mesh\n";
    contact->defineRigidBody(
        ctx, std::make_unique<mfem_mgis::MeshRigidBody3D>(
                 floor_mesh, std::vector<mfem_mgis::size_type>{}, false,
                 std::nullopt)) |
        or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    if (is_elimination) {
      // the elimination of the multi-point constraints requires its own
      // linear solver when the main one is iterative (issue #588)
      mfem_mgis::unit_tests::setEliminationLinearSolver(
          mfem_mgis::may_abort, ctx, problem, parameters);
    }
    // set the solver parameters: the monolithic Karush-Kuhn-Tucker system
    // resolves the contact and the friction fixed point in a single Newton
    // iteration, which converges quadratically. The relative tolerance can
    // be overridden through the command line; the default is 1e-5, as in
    // Cast3MCoulomb3DTest
    const auto rel_tol =
        parameters.relative_tolerance > 0
            ? parameters.relative_tolerance
            : (is_elimination ? mfem_mgis::real{1e-8} : mfem_mgis::real{1e-5});
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", rel_tol},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 100}}) |
        or_die;
    // positions of the degrees of freedom, used to locate the nodes of the
    // bottom face
    auto& implementation = problem.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        dim, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = mfem_mgis::GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    // time loop
    auto t = mfem_mgis::real{0.0};
    const auto dt = total_time / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm at t = " << t << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    // the contact constraint is the only one: its multipliers are the whole
    // multiplier vector. The normal rows carry the contact pressures, which
    // must be positive, and the tangential rows exposed for the sticking
    // nodes carry the tangential reactions, which must not exceed the
    // Coulomb bound. The multipliers are conjugate to the equilibrated rows:
    // the physical force carried by a row is its multiplier multiplied by
    // the norm of the row, see
    // ConstrainedNewtonSolver::getLagrangeMultipliers
    auto lambda = mfem::Vector{};
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    const auto& B = contact_ptr->getConstraintMatrix();
    const auto n_rows = B.Height();
    if (lambda.Size() < n_rows) {
      mfem_mgis::getErrorStream()
          << "invalid number of Lagrange multipliers: " << lambda.Size()
          << " instead of at least " << n_rows << "\n";
      return EXIT_FAILURE;
    }
    const auto base = lambda.Size() - n_rows;
    const auto row_norm = [&B](const int j) noexcept {
      auto s = mfem_mgis::real{};
      for (int k = 0; k != B.RowSize(j); ++k) {
        const auto v = B.GetRowEntries(j)[k];
        s += v * v;
      }
      return std::sqrt(s);
    };
    const auto& normal_rows = contact_ptr->getExposedNormalRows();
    const auto& tangent_rows = contact_ptr->getExposedTangentRows();
    auto lambda_min = mfem_mgis::real{0.0};
    auto lambda_max = mfem_mgis::real{0.0};
    auto bound_excess = mfem_mgis::real{0.0};
    auto n_active = 0;
    for (std::size_t r = 0; r != normal_rows.size(); ++r) {
      if (normal_rows[r] < 0) {
        continue;
      }
      const auto k = base + normal_rows[r];
      const auto p = lambda[k] * row_norm(normal_rows[r]);
      // the largest normal force over the candidate rows: the bound excess
      // is normalised by it, as in the Cast3M test case
      if (n_active == 0) {
        lambda_min = p;
        lambda_max = p;
      } else {
        lambda_min = std::min(lambda_min, p);
        lambda_max = std::max(lambda_max, p);
      }
      ++n_active;
      // excess of the tangential reaction over the Coulomb bound mu N on
      // the nodes carrying exposed tangential rows: a sticking node exposes
      // mesh_dimension - 1 tangential rows spanning the friction plane,
      // whose multipliers are the components of the tangential reaction
      const auto tr = tangent_rows[r];
      if (tr >= 0) {
        auto t2 = mfem_mgis::real{0.0};
        for (int j = 0; j != static_cast<int>(dim) - 1; ++j) {
          const auto tv = lambda[base + tr + j] * row_norm(tr + j);
          t2 += tv * tv;
        }
        const auto excess = lambda_max > 0.0
                                ? (std::sqrt(t2) - mu_f * p) / lambda_max
                                : mfem_mgis::real{0.0};
        bound_excess = std::max(bound_excess, excess);
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &lambda_min, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MIN,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &lambda_max, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &bound_excess, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &n_active, 1, MPI_INT, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    if (n_active == 0) {
      mfem_mgis::getErrorStream()
          << "no candidate row carries a positive normal reaction\n";
      success = false;
    }
    mfem_mgis::getOutputStream()
        << "active rows: " << n_active << ", pressure range: [" << lambda_min
        << ", " << lambda_max
        << "], maximum relative Coulomb bound excess: " << bound_excess << "\n";
    if (lambda_min < -1e-10) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be non negative (p = " << lambda_min
          << ")\n";
      success = false;
    }
    if (lambda_max <= 1e-8) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be positive (p = " << lambda_max
          << ")\n";
      success = false;
    }
    // the Cast3M test case checks the Coulomb law at the precision of the
    // resolution (PRECISION = 2e-5); a larger tolerance is used here as the
    // tangential rows are exposed only for the sticking nodes and the
    // friction force of the slipping nodes is the saturated load, which
    // satisfies the bound by construction
    constexpr const auto bound_tolerance = mfem_mgis::real(1.0e-2);
    if (bound_excess > bound_tolerance) {
      mfem_mgis::getErrorStream()
          << "the Coulomb bound is exceeded by " << bound_excess << " which "
          << "exceeds the tolerance " << bound_tolerance << "\n";
      success = false;
    }
    // comparison of the deformed bottom face with the floor and check that
    // sliding occurs. In parallel computations a degree of freedom is owned
    // by one process: the check is carried out on the owned degrees of
    // freedom and the results are summed over the processes
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    auto min_z = std::numeric_limits<mfem_mgis::real>::max();
    // maximum horizontal displacement of the bottom face nodes: sliding
    // must occur
    auto max_ux = mfem_mgis::real{0.0};
    for (int n = 0; n != fespace.GetNDofs(); ++n) {
      auto dofs = std::array<int, dim>{};
      for (int i = 0; i != static_cast<int>(dim); ++i) {
        dofs[i] = fespace.DofToVDof(n, i);
        if constexpr (parallel) {
#ifdef MFEM_USE_MPI
          dofs[i] = fespace.GetLocalTDofNumber(dofs[i]);
#endif /* MFEM_USE_MPI */
        }
      }
      if (dofs[2] < 0) {
        continue;  // the z degree of freedom is not owned by this process
      }
      const auto z = positions[dofs[2]];
      if (std::abs(z - 0.1) > 1e-9) {
        continue;
      }
      min_z = std::min(min_z, z + u[dofs[2]]);
      if (dofs[0] >= 0) {
        max_ux = std::max(max_ux, std::abs(u[dofs[0]]));
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &min_z, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MIN,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &max_ux, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    mfem_mgis::getOutputStream()
        << "minimum deformed z of the bottom face: " << min_z
        << ", maximum horizontal displacement of the bottom face: " << max_ux
        << "\n";
    if (min_z < -1e-8) {
      mfem_mgis::getErrorStream()
          << "the bottom face transverses the floor (z = " << min_z << ")\n";
      success = false;
    }
    if (max_ux <= 1e-2) {
      mfem_mgis::getErrorStream()
          << "no sliding occurs at the bottom face (max ux = " << max_ux
          << ")\n";
      success = false;
    }
    // comparison with the reactions recorded from Cast3M with castem24: the
    // total force exerted by the rigid body on the structure through the
    // contact. The floor being planar, the reactions are the ones of
    // Cast3MCoulomb3DTest, within the same tolerances
    auto reaction = contact_ptr->computeContactReaction(
        mfem::Vector(lambda, base, n_rows), u);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, reaction.GetData(), static_cast<int>(dim),
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    mfem_mgis::getOutputStream()
        << "contact reaction: FX = " << reaction[0] << ", FY = " << reaction[1]
        << ", FZ = " << reaction[2] << "\n";
    // the reactions recorded from Cast3M: FX = -10.5788, FY = -2.2881e-4,
    // FZ = 53.0177. The tolerances account for the difference of time
    // integration (PASAPAS sub-iterations in Cast3M, Newton steps here) on
    // the same spatial grid
    constexpr const auto fx_cast3m = mfem_mgis::real(-10.5788);
    constexpr const auto fy_cast3m = mfem_mgis::real(-2.2881e-4);
    constexpr const auto fz_cast3m = mfem_mgis::real(53.0177);
    constexpr const auto reaction_tolerance = mfem_mgis::real(2e-2);
    if (std::abs(reaction[0] - fx_cast3m) >
        reaction_tolerance * std::abs(fx_cast3m)) {
      mfem_mgis::getErrorStream()
          << "invalid tangential reaction FX = " << reaction[0]
          << " instead of " << fx_cast3m << "\n";
      success = false;
    }
    if (std::abs(reaction[1] - fy_cast3m) >
        reaction_tolerance * std::abs(fz_cast3m)) {
      mfem_mgis::getErrorStream()
          << "invalid tangential reaction FY = " << reaction[1]
          << " instead of " << fy_cast3m << "\n";
      success = false;
    }
    if (std::abs(reaction[2] - fz_cast3m) >
        reaction_tolerance * std::abs(fz_cast3m)) {
      mfem_mgis::getErrorStream()
          << "invalid normal reaction FZ = " << reaction[2] << " instead of "
          << fz_cast3m << "\n";
      success = false;
    }
    mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
    return success ? EXIT_SUCCESS : EXIT_FAILURE;
  }  // end of run

}  // namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  // the rigid floor can be built from a second-order mesh (issue #604): the
  // midside nodes sit at the edge midpoints, hence the faces of the slab
  // remain planar and the reactions are the ones of issue #587. The
  // test-specific flag is extracted before the shared parser, which rejects
  // the options it does not know
  auto second_order = false;
  std::vector<char*> test_argv{};
  test_argv.reserve(static_cast<std::size_t>(argc));
  for (int i = 0; i != argc; ++i) {
    const std::string_view arg = argv[i];
    if ((arg == "--second-order") || (arg == "-s2")) {
      second_order = true;
    } else {
      test_argv.push_back(argv[i]);
    }
  }
  mfem_mgis::unit_tests::parseCommandLineOptions(
      parameters, static_cast<int>(test_argv.size()), test_argv.data(),
      false);
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    return run<true>(ctx, parameters, second_order);
#else  /* MFEM_USE_MPI */
    mfem_mgis::getErrorStream()
        << "Cast3MCoulomb3DMeshFloorTest: parallel computations are not "
           "supported\n";
    return EXIT_FAILURE;
#endif /* MFEM_USE_MPI */
  }
  return run<false>(ctx, parameters, second_order);
}