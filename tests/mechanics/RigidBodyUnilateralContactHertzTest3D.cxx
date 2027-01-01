/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactHertzTest3D.cxx
 * \brief  Three dimensional Hertzian contact test: a rigid spherical
 * indenter presses on the top face of an elastic block.
 *
 * The test reproduces the classical Hertz problem of a sphere pressed
 * against a large elastic body. The indenter carries a prescribed downward
 * translation, the elastic block being clamped along its bottom face. The
 * indentation is prescribed through the motion of the rigid indenter, which
 * descends with a constant speed, so that the total indentation depth is
 * delta at the end of the time loop. The small strain hypothesis is used, so
 * that the gap is measured at the reference position of the nodes, which is
 * consistent with the linear elasticity assumptions of the Hertz theory.
 *
 * The indenter is defined in two ways and the checks are run for every
 * variant:
 *
 * - a `SphereRigidBody3D` built by the `RigidBodyFactory` from a dictionary
 *   of parameters, the descent being provided by the `Motion` parameter of
 *   the body;
 * - a `GeneralRigidBody3D` built by the implicit surface of the indenter,
 *   `f(x, y, z, t) = hypot(hypot(x - cx, y - cy), z - cz(t)) - R`, defined
 *   with the `defineRigidBodyOuterSurface` method, the descent being encoded
 *   in the time dependence of the surface.
 *
 * The problem is symmetric about the indenter axis, so only the quarter-domain
 * on one side of each symmetry plane is modelled: the symmetry conditions
 * u_x = 0 and u_y = 0 are imposed on the two cuts. The total contact force is
 * recovered by multiplying the force summed over the modeled part of the
 * domain by four.
 *
 * The results are compared with the analytical Hertz solution of a sphere
 * pressed against a flat surface. With `E*` the effective modulus and `R`
 * the reduced radius of the contact,
 *
 * ```
 * 1 / E* = (1 - nu_1^2) / E_1 + (1 - nu_2^2) / E_2
 * 1 / R  = 1 / R_1 + 1 / R_2
 * ```
 *
 * the indenter being rigid (`E_2` infinite) and the block being flat
 * (`R_2` infinite), `E* = E / (1 - nu^2)` and `R` is the radius of the
 * indenter. The contact radius `a` and the indentation depth `delta` are
 * related by `a = sqrt(R delta)` and the total normal force reads
 *
 * ```
 * F = (4 / 3) E* R^(1 / 2) delta^(3 / 2)
 * ```
 *
 * The pressure distribution over the contact circle reads
 *
 * ```
 * p(r) = p0 sqrt(1 - (r / a)^2),    r <= a
 * ```
 *
 * with the peak pressure `p0 = 3 F / (2 pi a^2) = (2 E* / pi) sqrt(delta / R)`
 * and the mean pressure `p_m = F / (pi a^2) = (2 / 3) p0`.
 *
 * The following quantities are checked against the analytical relations,
 * with a 5% relative tolerance:
 *
 * - the total contact force F = 4 sum_i lambda_i h_i, recovered from the
 *   Lagrange multipliers of the active rows, against the analytical force
 *   F = (4/3) E* a^3 / R = (4/3) E* R^(1/2) delta^(3/2) for the contact
 *   radius a = sqrt(R delta) of the prescribed indentation depth;
 * - the vertical displacement of the contacted nodes against the closure
 *   profile u_z(r) = r^2 / (2 R) - delta.
 *
 * The finite size of the block makes the force-indentation relation of the
 * discrete problem differ from the half-space relation. The peak pressure
 * is not checked: the half-space pressure formulae and the subsurface
 * stress field are asymptotic and the lateral extent of the block truncates
 * the lateral stress field, an effect that would require a mesh this large
 * that is not affordable for a unit test.
 *
 * The displacement check is run sequentially; in parallel computations, the
 * checks based on the contact forces are run on the sums reduced over the
 * processes. Since the main linear solver is iterative, the elimination linear
 * solver is set and the nonlinear tolerance is relaxed with respect to the two
 * dimensional test: the iterative elimination leaves a small residual floor
 * above the default nonlinear tolerance.
 *
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <vector>

#include <mfem/fem/coefficient.hpp>
#include <mfem/fem/gridfunc.hpp>
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  //! \brief radius of the spherical indenter
  constexpr const auto R = mfem_mgis::real(10.0);
  //! \brief x and y coordinates of the axis of symmetry
  constexpr const auto cx = mfem_mgis::real(0.5);
  constexpr const auto cy = mfem_mgis::real(0.5);
  //! \brief z coordinate of the top face of the block (the contacted face)
  constexpr const auto top = mfem_mgis::real(1.0);
  //! \brief z coordinate of the indenter centre at t = 0; the indenter is
  //! tangent to the top face at t = 0
  constexpr const auto cz0 = top + R;
  //! \brief Poisson's ratio of the elastic block
  constexpr const auto nu = mfem_mgis::real(0.3);
  //! \brief first Lame coefficient of the elastic block
  constexpr const auto lambda0 = mfem_mgis::real(3.0);
  //! \brief shear modulus of the elastic block
  constexpr const auto mu = mfem_mgis::real(2.0);
  //! \brief Young's modulus of the elastic block
  constexpr const auto E = mu * (3.0 * lambda0 + 2.0 * mu) / (lambda0 + mu);
  //! \brief effective modulus: the indenter is rigid
  constexpr const auto Estar = E / (1.0 - nu * nu);
  //! \brief target contact radius, used to prescribe the indentation
  constexpr const auto atarget = mfem_mgis::real(0.15);
  //! \brief number of time steps
  constexpr const auto nbsteps = mfem_mgis::size_type{2};
  //! \brief total duration of the time loop
  constexpr const auto T = mfem_mgis::real(1.0);

  /*!
   * \brief indentation depth associated with the target contact radius,
   * from the 3D Hertz relation a = sqrt(R delta)
   * \return the prescribed indentation depth
   */
  mfem_mgis::real prescribedIndentation() noexcept {
    return atarget * atarget / R;
  }  // end of prescribedIndentation

  /*!
   * \brief build a non linear evolution problem solved with the constrained
   * Newton solver selected by the test parameters: a linear elastic material
   * with lambda = 3 and mu = 2 (nu = 0.3) in three dimensions
   */
  mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{3};
    auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                       ctx,
                       mfem_mgis::Parameters{
                           {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(3, {0.5, 0.5, 1.0}, {0.75, 0.75, 0.5}, {16, 16, 32})},
                           {"FiniteElementFamily", "H1"},
                           {"FiniteElementOrder", parameters.order},
                           {"UnknownsSize", dim},
                           {"NumberOfUniformRefinements", 0},
                           {"Hypothesis", "Tridimensional"},
                           {"NonLinearSolver",
                            mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                                   mfem_mgis::Parameters{}}}},
                           {"Parallel", bool(parameters.parallel)}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           lambda0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    return problem;
  }  // end of buildProblem

  //! \brief contact data extracted from the constraint and the solution
  struct ContactData {
    //! \brief number of active rows
    std::size_t n_active = 0;
    //! \brief total contact force over the modeled part of the domain
    //! (sum of the nodal contact forces lambda_i h_i)
    mfem_mgis::real force = 0.0;
    //! \brief radial coordinates of the active nodes, reduced to the axis
    std::vector<mfem_mgis::real> rs;
    //! \brief vertical displacements of the active nodes
    std::vector<mfem_mgis::real> uzs;
  };

  /*!
   * \brief extract the contact data from the constraint and the solution.
   * Each candidate row is associated with a single node; the rows of the
   * exposed (active) constraint matrix are the active candidate rows, in
   * candidate order, hence the k-th multiplier belongs to the k-th active
   * candidate row. The row scale h_i is the norm of the row entries, so that
   * the product lambda_i h_i is the nodal contact force.
   * The position of the active nodes is obtained by projecting coefficient
   * functions onto the finite element space: for each dimension d,
   * projecting the vector coefficient whose components are all equal to
   * x[d] gives, for each true degree of freedom, the d-th coordinate of the
   * node owning that degree of freedom. This avoids any assumption on the
   * numbering of the local vertices in parallel computations.
   * \param[in] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] contact: the contact constraint
   * \param[in] u: the unknowns at the end of the time step
   * \param[in] fespace: the finite element space
   * \return the contact data
   */
  template <bool parallel>
  ContactData extractContactData(
      mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::RigidBodyUnilateralContact& contact,
      const mfem::Vector& u,
      const mfem_mgis::FiniteElementSpace<parallel>& fespace_c) {
    ContactData data;
    // the finite element space is not modified, hence the const_cast
    auto& fespace =
        const_cast<mfem_mgis::FiniteElementSpace<parallel>&>(fespace_c);
    constexpr const auto dim = 3;
    const auto true_vsize = fespace.GetTrueVSize();
    // the true degrees of freedom are numbered component by component, hence
    // the remainder modulo the number of degrees of freedom per component
    // identifies the node
    const auto n_per_comp = true_vsize / dim;
    // the coordinates of the nodes owning each true degree of freedom
    auto coords = std::vector<std::vector<mfem_mgis::real>>(
        dim, std::vector<mfem_mgis::real>(true_vsize));
    for (auto d = 0; d != dim; ++d) {
      mfem::VectorFunctionCoefficient coeff(
          dim, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
      mfem_mgis::GridFunction<parallel> f(&fespace);
      f.ProjectCoefficient(coeff);
      mfem::Vector values;
      f.GetTrueDofs(values);
      for (int t = 0; t != values.Size(); ++t) {
        coords[d][t] = values[t];
      }
    }
    const auto* cand = contact.getCandidateConstraintMatrix().get();
    const auto& active = contact.getConstraintMatrix();
    data.n_active = static_cast<std::size_t>(active.Height());
    // each candidate row is associated with a single node: the node is
    // derived from any of the row columns, since the column order within a
    // row is not guaranteed
    auto row_of_node = std::map<int, int>{};
    for (int r = 0; r != cand->Height(); ++r) {
      if (cand->RowSize(r) != 0) {
        row_of_node[cand->GetRowColumns(r)[0] % n_per_comp] = r;
      }
    }
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return data;
    }
    if (static_cast<std::size_t>(lambda.Size()) != data.n_active) {
      mfem_mgis::getErrorStream()
          << "the number of multipliers (" << lambda.Size()
          << ") does not match the number of active rows (" << data.n_active
          << ")\n";
      return data;
    }
    for (int k = 0; k != active.Height(); ++k) {
      const auto first_col = active.GetRowColumns(k)[0];
      const auto it = row_of_node.find(first_col % n_per_comp);
      if (it == row_of_node.end()) {
        mfem_mgis::getErrorStream()
            << "cannot match the active row " << k << " with a candidate row "
            << "(column = " << first_col
            << ", candidate rows = " << cand->Height() << ")\n";
        return data;
      }
      const auto r = it->second;
      // the row scale is the norm of the row entries
      auto scale = mfem_mgis::real{};
      for (int j = 0; j != cand->RowSize(r); ++j) {
        const auto e = cand->GetRowEntries(r)[j];
        scale += e * e;
      }
      scale = std::sqrt(scale);
      // any column of the row gives the same node
      const auto dx = coords[0][first_col] - cx;
      const auto dy = coords[1][first_col] - cy;
      const auto r2 = dx * dx + dy * dy;
      // the vertical displacement: the true degrees of freedom are numbered
      // component by component (x < y < z), hence the vertical component is
      // the largest column of the row
      auto uz_col = first_col;
      for (int j = 1; j != active.RowSize(k); ++j) {
        uz_col = std::max(uz_col, active.GetRowColumns(k)[j]);
      }
      const auto force = lambda(k) * scale;
      data.force += force;
      data.rs.push_back(std::sqrt(r2));
      data.uzs.push_back(u(uz_col));
    }
    return data;
  }  // end of extractContactData

  //! \brief the indenter variants exercised by the test
  enum class Indenter {
    //! \brief SphereRigidBody3D built by the RigidBodyFactory
    factory,
    //! \brief GeneralRigidBody3D built by an implicit surface
    general
  };

  //! \brief string representation of an indenter variant
  std::string toString(const Indenter indenter) {
    switch (indenter) {
      case Indenter::factory:
        return "SphereRigidBody3D from the factory";
      case Indenter::general:
        return "GeneralRigidBody3D from an implicit surface";
    }
    return "unknown indenter";
  }

  /*!
   * \brief run the Hertz verification for one indenter variant
   *
   * The problem, the time loop and the checks are the same for every
   * variant; only the definition of the indenter differs: it is either
   * built by the RigidBodyFactory (SphereRigidBody3D carrying the motion
   * provided by the Motion parameter) or by the implicit surface of the
   * indenter (GeneralRigidBody3D, the descent being encoded in the time
   * dependence of the surface).
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] indenter: the indenter variant
   * \param[in, out] success: set to false if a check fails
   * \return false on fatal error, true otherwise
   */
  bool runHertzTest(mgis::Context& ctx,
                    const mfem_mgis::unit_tests::TestParameters& parameters,
                    const Indenter indenter,
                    bool& success) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto check = [&success, indenter](
                           const bool b, const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream()
            << "RigidBodyUnilateralContactHertzTest3D [" << toString(indenter)
            << "]: " << msg << "\n";
        success = false;
      }
    };
    const bool sequential = parameters.parallel == 0;

    // the problem: the bottom face (attribute 1) is clamped and the two
    // symmetry cuts (attribute 5: x = cx, attribute 2: y = cy) enforce
    // u_x = 0 and u_y = 0, which reduces the problem to the quarter-domain
    // [cx, 1] x [cy, 1] x [0, top]
    auto problem = buildProblem(ctx, parameters);
    for (const auto i : {0, 1, 2}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    problem.addUniformDirichletBoundaryCondition(
        ctx, mfem_mgis::Parameters{{"Boundary", 5}, {"Component", 0}}) |
        or_die;
    problem.addUniformDirichletBoundaryCondition(
        ctx, mfem_mgis::Parameters{{"Boundary", 2}, {"Component", 1}}) |
        or_die;
    // the contact constraint: the top face (attribute 6) is in unilateral
    // contact with the spherical indenter, whose centre descends from
    // (cx, cy, cz0) with the speed delta / T
    const auto delta = prescribedIndentation();
    const auto v = delta / T;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{6}) |
        or_die;
    switch (indenter) {
      case Indenter::factory: {
        // the indenter is built by the RigidBodyFactory: the descent is
        // provided by the Motion parameter of the body
        auto body = mfem_mgis::RigidBodyFactory::get().generate(
            ctx, "Sphere",
            mfem_mgis::Parameters{
                {"Center", mfem_mgis::list{cx, cy, cz0}},
                {"Radius", R},
                {"Motion", mfem_mgis::Parameters{
                               {"Origin", mfem_mgis::list{0.0, 0.0, 0.0}},
                               {"Velocity", mfem_mgis::list{0.0, 0.0, -v}}}}});
        if (isInvalid(body)) {
          mfem_mgis::getErrorStream()
              << "cannot build the spherical indenter with the "
                 "RigidBodyFactory\n"
              << ctx.getErrorMessage() << "\n";
          return false;
        }
        contact->defineRigidBody(ctx, *body) | or_die;
        break;
      }
      case Indenter::general: {
        // the indenter is the sphere of radius R whose centre descends from
        // (cx, cy, cz0) with the speed v: its outer surface reads
        // hypot(hypot(x - cx, y - cy), z - cz(t)) = R, with
        // cz(t) = cz0 - v t. The function is positive outside the indenter
        // and its gradient is the outward unit normal of the surface
        const auto cz = [v](const mfem_mgis::real t) noexcept {
          return cz0 - v * t;
        };
        const auto dist =
            [cz](const mfem_mgis::real x, const mfem_mgis::real y,
                 const mfem_mgis::real z, const mfem_mgis::real t) noexcept {
              return std::hypot(std::hypot(x - cx, y - cy), z - cz(t));
            };
        contact->defineRigidBodyOuterSurface(
            ctx,
            [dist](const mfem_mgis::real x, const mfem_mgis::real y,
                   const mfem_mgis::real z,
                   const mfem_mgis::real t) noexcept {
              return dist(x, y, z, t) - R;
            },
            [dist](const mfem_mgis::real x, const mfem_mgis::real y,
                   const mfem_mgis::real z, const mfem_mgis::real t) noexcept {
              return (x - cx) / dist(x, y, z, t);
            },
            [dist](const mfem_mgis::real x, const mfem_mgis::real y,
                   const mfem_mgis::real z, const mfem_mgis::real t) noexcept {
              return (y - cy) / dist(x, y, z, t);
            },
            [dist, cz](const mfem_mgis::real x, const mfem_mgis::real y,
                       const mfem_mgis::real z,
                       const mfem_mgis::real t) noexcept {
              return (z - cz(t)) / dist(x, y, z, t);
            }) |
            or_die;
        break;
      }
    }
    // the small strain hypothesis is consistent with the linear elasticity
    // assumptions of the Hertz theory
    contact->setSmallStrainHypothesis(true);
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // linear solver and solver parameters. The elimination linear solver is
    // required when the main linear solver is iterative; it is set
    // unconditionally
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    mfem_mgis::unit_tests::setEliminationLinearSolver(mfem_mgis::may_abort, ctx,
                                                      problem, parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-8},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;

    // time loop
    auto t = 0.0;
    const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      if (!problem.solve(ctx, t, dt)) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (step " << i + 1
            << ")\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }

    auto fed = problem.getFiniteElementDiscretization();
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    if (sequential) {
      if (u.Size() != 3 * fed.getMesh<false>().GetNV()) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return false;
      }
    } else {
#ifdef MFEM_USE_MPI
      if (u.Size() != fed.getFiniteElementSpace<true>().GetTrueVSize()) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return false;
      }
#endif /* MFEM_USE_MPI */
    }

    ContactData data;
    if (sequential) {
      data = extractContactData<false>(ctx, problem, *contact_ptr, u,
                                       fed.getFiniteElementSpace<false>());
    } else {
#ifdef MFEM_USE_MPI
      data = extractContactData<true>(ctx, problem, *contact_ptr, u,
                                      fed.getFiniteElementSpace<true>());
      // reduce the force and the number of active rows over the processes
      std::array<mfem_mgis::real, 2> buf{};
      buf[0] = data.force;
      buf[1] = static_cast<mfem_mgis::real>(data.n_active);
      MPI_Allreduce(MPI_IN_PLACE, buf.data(), 2, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      data.force = buf[0];
      data.n_active = static_cast<std::size_t>(buf[1]);
      data.rs.clear();
      data.uzs.clear();
#endif /* MFEM_USE_MPI */
    }

    check(data.n_active != 0, "the contact must be active");
    // the modeled part of the domain is a quarter of the full domain by
    // symmetry, hence the total contact force is four times the recovered sum
    const auto force_total = 4.0 * data.force;
    mfem_mgis::getOutputStream()
        << "Hertz test 3D [" << toString(indenter) << "]: delta = " << delta
        << ", F = " << force_total << ", active rows = " << data.n_active
        << "\n";

    // the analytical contact radius and force for the prescribed indentation
    // depth, from the 3D Hertz relations a = sqrt(R delta) and
    // F = (4/3) E* a^3 / R
    const auto a_analytical = std::sqrt(R * delta);
    const auto force_analytical =
        4.0 / 3.0 * Estar * a_analytical * a_analytical * a_analytical / R;
    mfem_mgis::getOutputStream() << "analytical solution: a = " << a_analytical
                                 << ", F = " << force_analytical << "\n";

    // the contact force is checked against the analytical Hertz force for the
    // prescribed indentation depth. The finite size of the block shifts the
    // force-indentation relation of the discrete problem with respect to the
    // half-space relation
    const auto force_err =
        std::abs(force_total - force_analytical) / force_analytical;
    mfem_mgis::getOutputStream() << "force: analytical = " << force_analytical
                                 << ", relative error = " << force_err << "\n";
    check(force_err < 5e-2,
          "the contact force does not match the Hertz "
          "solution (error: " +
              std::to_string(force_err) + ")");

    if (sequential) {
      // the vertical displacement of the contacted nodes must follow the
      // closure profile u_z(r) = r^2 / (2 R) - delta
      auto disp_err = mfem_mgis::real{};
      for (std::size_t k = 0; k != data.rs.size(); ++k) {
        const auto expected = data.rs[k] * data.rs[k] / (2.0 * R) - delta;
        disp_err = std::max(disp_err, std::abs(data.uzs[k] - expected));
      }
      const auto disp_err_rel = disp_err / delta;
      mfem_mgis::getOutputStream()
          << "maximum relative error on the vertical displacement of the "
          << "contacted nodes: " << disp_err_rel << "\n";
      check(disp_err_rel < 5e-2,
            "the vertical displacement of the contacted "
            "nodes does not match the closure profile");
    }
    return true;
  }  // end of runHertzTest

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  // every indenter variant is exercised: the analytic body built by the
  // factory and the implicit surface
  for (const auto indenter : {Indenter::factory, Indenter::general}) {
    if (!runHertzTest(ctx, parameters, indenter, success)) {
      return EXIT_FAILURE;
    }
  }
  if (!success) {
    return EXIT_FAILURE;
  }
  mfem_mgis::getOutputStream() << "OK\n";
  return EXIT_SUCCESS;
}  // end of main
