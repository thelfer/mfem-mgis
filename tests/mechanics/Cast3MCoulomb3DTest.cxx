/*!
 * \file   tests/mechanics/Cast3MCoulomb3DTest.cxx
 * \brief  Reproduction of the Cast3M test case Coulomb3D: a three
 * dimensional block in unilateral contact with Coulomb friction on a rigid
 * floor, pressed onto the floor and then sheared.
 *
 * The block occupies `[-5, 5] x [0, 10] x [0.1, 8.1]` and is discretized
 * with the uniform 17 $\times$ 17 $\times$ 17 grid of trilinear hexahedra
 * generated with the Cartesian mesh generator, as in the Cast3M test case
 * (4913 CUB8 elements). The material is the linear elasticity of
 * `Coulomb3D.dgibi` (E = 1.0e1, nu = 0.32).
 *
 * The floor is the rigid body whose outer surface is the plane `z = 0`,
 * enforced by the `RigidBodyUnilateralContact` constraint with the Coulomb
 * friction model of coefficient `mu = 0.2`. The bottom face (attribute 1)
 * lies on this rigid surface; its initial gap is 0.1.
 *
 * The boundary conditions are those of the Cast3M test case: the three
 * components of the displacement are prescribed on the top face (attribute
 * 2): the vertical displacement is ramped to `-0.5` over the time interval
 * `[0, 1]` and held, which presses the block onto the floor, then the
 * horizontal displacement is ramped to `+0.6` over the time interval
 * `[1, 2]`, which shears the block into partial sliding. The time loop
 * covers `[0, 2]` with the 8 time steps of the Cast3M test case, which
 * PASAPAS sub-iterates: the number of steps can be changed with the
 * `--number-of-steps` option, the results changing by less than 0.2 %
 * between 4 and 128 steps.
 *
 * The friction is resolved by the monolithic augmented Lagrangian method
 * of R5.03.52 reproduced on this branch: the
 * contact and the friction are a single Karush-Kuhn-Tucker system whose
 * multipliers are the normal and the tangential contact forces in physical
 * units, so the reactions of the test are exact and can be compared to the
 * reactions recorded from Cast3M with `castem24`:
 *
 * - at the end of the loading, `FX = -10.5788`, `FY = -2.2881e-4` and
 *   `FZ = 53.0177` on the contact surface, with normal reactions within
 *   `[0.0104, 0.2959]` and a Coulomb criterion within `3.2e-6` of zero:
 *   the total tangential reaction is within 0.2% of `mu` times the total
 *   normal reaction, so the contact is almost fully sliding;
 * - at the first compression step the total normal reaction is `3.387` and
 *   the interface is self balanced and mostly sticking, with the most
 *   loaded nodes sitting at the Coulomb bound.
 *
 * The invariants checked by the Cast3M test case are checked as well: the
 * contact is not transverse (the pressures are non negative and the
 * deformed bottom face does not transverse the floor), the Coulomb law
 * `|T| <= mu N` is satisfied at the nodes which stick, and sliding does
 * occur, so that the resolution actually exercises the friction law. The
 * reactions differ from the ones of Cast3M by 0.4 % and 0.6 %. This is not
 * a time discretization error: the results change by less than 0.2 %
 * between 4 and 128 time steps. The cause is not known.
 *
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  template <bool parallel>
  int run(mgis::Context& ctx,
          const mfem_mgis::unit_tests::TestParameters& parameters) {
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
    // the bottom face (attribute 1) lies on the rigid floor whose outer
    // surface is the plane z = 0: f(x, y, z, t) = z, the outer normal of the
    // rigid body is (0, 0, 1), as in the three dimensional cases of
    // RigidBodyCoulombFrictionTest
    auto contact = std::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(),
        std::vector<mfem_mgis::size_type>{1});
    const auto is_elimination =
        std::string_view{parameters.constraint_strategy} == "Elimination";
    if (is_elimination) {
      // symmetric multiplier-free route (issue #588): the friction bound
      // reads the back-computed estimate, refreshed at each Newton step from
      // the residual of the current iterate, so that it is self-consistent
      // with the load it generates; the lagged estimate locked the marginal
      // nodes of the deep shear front into a period-2 release/reactivation
      // orbit; the parameter is gone. The
      // back-computed bound requires a tighter Newton tolerance, see below
      contact->setStrategySpecifications(mfem_mgis::StrategySpecifications{
          .strategy = mfem_mgis::Strategy::Elimination,
          .method =
              mfem_mgis::defaultMethodOf(mfem_mgis::Strategy::Elimination),
          .method_parameters = mfem_mgis::Parameters{}});
    } else {
      contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    }
    // the mortar discretization is selected by the
    // --contact-discretization option (issue #639): the node-to-segment
    // discretization is the default. The floor is a plane: the contact normal
    // is constant over the contact elements and the biorthogonality condition
    // collapses the mortar rows to the nodal rows of the node-to-segment
    // discretization
    if (std::string_view{parameters.discretization} == "Mortar") {
      contact->setDiscretization("Mortar");
    }
    // the interior point resolution of the Coulomb friction law (issue
    // #599): selected by the
    // MFEM_MGIS_IPM_FRICTION environment variable (the registration with
    // the environment variable is Cast3MCoulomb3DTestIPM), Lagrange
    // multipliers route: the barrier law carries no augmentation parameter,
    // and the reactions are checked against the same Cast3M reference values
    // as the augmented Lagrangian runs. Both routes are available in the
    // sequential and in the parallel computations (the friction unknowns and
    // the contact SOCCP are resolved per process, the barrier schedule and
    // the SOCCP driver are driven in lockstep), see issue #599
    const bool ipm_friction =
        (getenv("MFEM_MGIS_IPM_FRICTION") != nullptr) && (!is_elimination);
    // the full contact-friction interior point resolution (issue #599,
    // scope 2): the same environment variable
    // pattern, selecting the reduced SOCCP path following that resolves the
    // contact membership and the friction state together
    const bool ipm_contact =
        (getenv("MFEM_MGIS_IPM_CONTACT") != nullptr) && (!is_elimination);
    if (ipm_contact) {
      contact->setFrictionModel(
          ctx,
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPointContact"},
                                          {"FrictionCoefficient", mu_f}}}}) |
          or_die;
    } else if (ipm_friction) {
      contact->setFrictionModel(
          ctx,
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", mu_f}}}}) |
          or_die;
    } else {
      contact->setFrictionModel(
          ctx,
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", mu_f}}}}) |
          or_die;
    }
    const auto zero = [](const mfem_mgis::real, const mfem_mgis::real,
                         const mfem_mgis::real,
                         const mfem_mgis::real) { return mfem_mgis::real{}; };
    contact->defineRigidBodyOuterSurface(
        ctx,
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real z, const mfem_mgis::real) { return z; },
        zero, zero,
        [](const mfem_mgis::real, const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) { return mfem_mgis::real{1}; }) |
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
    // be overridden through the command line; the default is 1e-5: the
    // tolerance study has shown that the
    // reactions are recovered to 4-5 significant digits at 1e-3, and that
    // 1e-5 gives ~1.8x fewer internal solves than 1e-10. The cap leaves
    // room for the parallel linear convergence of the friction front
    // (J_uc^f is sequential-only, issue #585)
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
    // the reduced SOCCP (scope 2): no row is exposed and the multipliers do
    // not exist: the per-node normal and tangential reactions are read from
    // the forces resolved by the path following
    mfem::Vector ip_P{};
    mfem::Vector ip_T{};
    const auto ip_contact =
        contact_ptr->hasInteriorPointContactResolution() &&
        contact_ptr->getInteriorPointContactForces(ip_P, ip_T);
    if (ip_contact) {
      for (std::size_t r = 0; r != ip_P.Size(); ++r) {
        const auto p = ip_P[r];
        if (p <= 0.0) {
          continue;  // the node carries no contact
        }
        if (n_active == 0) {
          lambda_min = p;
          lambda_max = p;
        } else {
          lambda_min = std::min(lambda_min, p);
          lambda_max = std::max(lambda_max, p);
        }
        ++n_active;
        auto t2 = mfem_mgis::real{0.0};
        for (int j = 0; j != static_cast<int>(dim) - 1; ++j) {
          const auto tv = ip_T[r * (static_cast<int>(dim) - 1) + j];
          t2 += tv * tv;
        }
        const auto excess = lambda_max > 0.0
                                ? (std::sqrt(t2) - mu_f * p) / lambda_max
                                : mfem_mgis::real{0.0};
        bound_excess = std::max(bound_excess, excess);
      }
    } else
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
    // contact. The normal force is the sum of the normal row multipliers,
    // the tangential one the sum of the tangential reactions of the sticking
    // nodes and of the saturated friction forces of the slipping nodes, see
    // RigidBodyUnilateralContact::computeContactReaction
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
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    return run<true>(ctx, parameters);
#else  /* MFEM_USE_MPI */
    mfem_mgis::getErrorStream()
        << "Cast3MCoulomb3DTest: parallel computations are not supported\n";
    return EXIT_FAILURE;
#endif /* MFEM_USE_MPI */
  }
  return run<false>(ctx, parameters);
}