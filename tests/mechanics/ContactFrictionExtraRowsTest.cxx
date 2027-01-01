/*!
 * \file   tests/mechanics/ContactFrictionExtraRowsTest.cxx
 * \brief  Tests of the combination of the interior point resolution of the
 * Coulomb friction law (issue #599, scope 1) with the extra rows path of
 * the parallel coupled KKT system (issue #572): a block in unilateral
 * contact with Coulomb friction on a rigid foundation is pressed onto the
 * foundation and sheared, while the horizontal displacements of two nodes
 * owned by distinct processes are tied through a global row whose columns
 * span the processes. The friction unknowns follow the multiplier rows of
 * each process in the interleaved ordering, while the cached parallel
 * matrices of the extra rows path number the multiplier rows without them:
 * the test checks that the coupled system assembles and that the
 * resolution satisfies the contact, the friction and the tie laws
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/GlobalRowTieConstraint.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("ContactFrictionExtraRowsTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the elements are split into vertical strips, one
  //! per process: each process owns the vertices of its strip, so that the
  //! tied nodes can be selected on distinct processes. NOTE: the cyclic
  //! partitioning of the elements would own the vertices in a badly
  //! balanced way, the ownership being that of the process owning the
  //! element with the smallest index
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh() {
    auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto nranks = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto* const e = m.GetElement(i);
        auto verts = mfem::Array<int>(e->GetNVertices());
        e->GetVertices(verts);
        auto cx = 0.0;
        for (int j = 0; j != e->GetNVertices(); ++j) {
          cx += m.GetVertex(verts[j])[0];
        }
        cx /= e->GetNVertices();
        partition[i] =
            std::min(nranks - 1, static_cast<int>(cx * nranks));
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

  //! \brief displacement of the top of the block: press ramps during [0, 1],
  //! the shear ramps during [1, 2]
  struct PrescribedMotion {
    //! \brief vertical displacement: the block is pressed onto the foundation
    real press;
    //! \brief horizontal displacement: the top of the block is sheared
    real shear;
  };  // end of struct PrescribedMotion

  static PrescribedMotion motionAt(const real t) {
    if (t <= 1) {
      return {.press = -0.05 * t, .shear = 0};
    }
    if (t <= 2) {
      return {.press = -0.05, .shear = 0.2 * (t - 1)};
    }
    return {.press = -0.05, .shear = 0.2};
  }  // end of motionAt

  /*!
   * \brief select the coordinates of the nodes tied by the global row
   *
   * The tied nodes are selected among the nodes whose ordinate is strictly
   * between 0 and 1: the nodes of the bottom boundary carry the contact and
   * the nodes of the top boundary carry the Dirichlet condition of the
   * problem, hence tying their horizontal displacement would mix the
   * constraints. In parallel computations, the first node owned by the
   * process 1 and the first node owned by the process 0 are selected, so
   * that the global row spans the two processes, is owned by the process 1
   * and carries the remote column of the process 0. The selection is
   * deterministic: the candidates are gathered and
   * attributed to the process owning their global true dof number, which is
   * the prefix sum of the local true sizes in process order, and sorted by
   * global true dof number
   * \param[in] fed: finite element discretization
   * \return the coordinates of the two tied nodes
   */
  template <bool parallel>
  static std::pair<std::pair<real, real>, std::pair<real, real>> selectTiedNodes(
      const FiniteElementDiscretization& fed) {
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      auto& mesh = fed.getMesh<true>();
      auto& fespace = fed.getFiniteElementSpace<true>();
      const auto comm = fespace.GetComm();
      const auto nranks = getMPISize(comm);
      check(nranks >= 2, "the test requires at least two processes");
      // the local candidates: the global true dof number of the horizontal
      // displacement, the abscissa and the ordinate of each node whose
      // ordinate is strictly between 0 and 1
      auto local = std::vector<real>{};
      for (int i = 0; i != mesh.GetNV(); ++i) {
        const auto& v = mesh.GetVertex(i);
        if ((v[1] > 1e-12) && (v[1] < 1 - 1e-12)) {
          local.push_back(static_cast<real>(
              fespace.GetGlobalTDofNumber(fespace.DofToVDof(i, 0))));
          local.push_back(v[0]);
          local.push_back(v[1]);
        }
      }
      // gather the candidates: one Allgatherv of (g, x, y) triples. NOTE:
      // the local mesh can contain vertices owned by other processes, hence
      // a candidate is attributed to the process owning its global true dof
      // number, not to the process listing it
      const auto nl = static_cast<int>(local.size());
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&nl, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto p = 0; p != nranks; ++p) {
        displs[p] = total;
        total += counts[p];
      }
      auto all = std::vector<real>(total);
      MPI_Allgatherv(local.data(), nl,
                     mfem::MPITypeMap<real>::mpi_type, all.data(),
                     counts.data(), displs.data(),
                     mfem::MPITypeMap<real>::mpi_type, comm);
      // the global true dof offsets: the prefix sum of the local true sizes
      // in process order
      const auto ltdof = fespace.GetTrueVSize();
      auto sizes = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, sizes.data(), 1, MPI_INT, comm);
      auto offsets = std::vector<long long>(nranks + 1, 0);
      for (auto p = 0; p != nranks; ++p) {
        offsets[p + 1] = offsets[p] + sizes[p];
      }
      // attribute the candidates to their owners, sort them by global true
      // dof number, skip the duplicates and select the first ones: the
      // selection is the same on all the processes
      auto per_owner =
          std::vector<std::vector<std::pair<long long,
                                            std::pair<real, real>>>>(
              static_cast<std::size_t>(nranks));
      for (auto k = 0; k != total; k += 3) {
        auto owner = -1;
        const auto g = static_cast<long long>(all[k]);
        for (auto p = 0; (p != nranks) && (owner < 0); ++p) {
          if ((g >= offsets[p]) && (g < offsets[p + 1])) {
            owner = p;
          }
        }
        if (owner >= 0) {
          per_owner[static_cast<std::size_t>(owner)].push_back(
              {g, {all[k + 1], all[k + 2]}});
        }
      }
      auto result =
          std::vector<std::vector<std::pair<real, real>>>(
              static_cast<std::size_t>(nranks));
      for (auto p = 0; p != nranks; ++p) {
        auto& list = per_owner[static_cast<std::size_t>(p)];
        std::sort(list.begin(), list.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        long long previous = -1;
        for (const auto& c : list) {
          if (c.first == previous) {
            continue;
          }
          previous = c.first;
          if (static_cast<int>(result[static_cast<std::size_t>(p)].size()) <
              1) {
            result[static_cast<std::size_t>(p)].push_back(c.second);
          }
        }
      }
      check((result.size() >= 2) && !result[0].empty() && !result[1].empty(),
            "the tied nodes were not found: the processes must own nodes "
            "whose ordinate is strictly between 0 and 1");
      // the node owned by the process 1 is returned first: it owns the
      // global row, which then carries the remote column of the process 0.
      // The remote rows of the cached parallel matrices are numbered
      // without the friction unknowns (see the extra rows path of the
      // coupled assembly): the row owned by the process 1 is mapped through
      // the friction-less numbering of the processes preceding it, which
      // carry their friction unknowns
      return {result[1].front(), result[0].front()};
    }
#endif /* MFEM_USE_MPI */
    // in sequential computations, the first two nodes in the dof ordering
    auto& mesh = fed.getMesh<false>();
    auto& fespace = fed.getFiniteElementSpace<false>();
    auto candidates =
        std::vector<std::pair<int, std::pair<real, real>>>{};
    for (int i = 0; i != mesh.GetNV(); ++i) {
      const auto& v = mesh.GetVertex(i);
      if ((v[1] > 1e-12) && (v[1] < 1 - 1e-12)) {
        candidates.push_back({fespace.DofToVDof(i, 0), {v[0], v[1]}});
      }
    }
    std::sort(candidates.begin(), candidates.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    check(candidates.size() >= 2, "the tied nodes were not found");
    return {candidates[0].second, candidates[1].second};
  }  // end of selectTiedNodes

  /*!
   * \brief check that the global row of the tie constraint is enforced at
   * the solution
   * \param[in] problem: non linear evolution problem
   * \param[in] c: the tie constraint
   */
  template <bool parallel>
  static void checkTieEnforcement(NonLinearEvolutionProblem& problem,
                                  const GlobalRowTieConstraint& c) {
    const auto& u = problem.getUnknowns(ets);
    auto fed = problem.getFiniteElementDiscretization();
    const auto* const G = c.getGlobalRows().get();
    // the violation of the worst owned row and its imposed value: the
    // processes owning no row contribute zero
    auto violation = real{0};
    auto imposed = real{0};
    auto ok = 1;
    const auto check_row = [&violation, &imposed, &ok](
                               const mfem::SparseMatrix& G, const int r,
                               const mfem::Vector& u, const mfem::Vector& rhs) {
      auto value = real{0};
      for (int j = 0; j != G.RowSize(r); ++j) {
        value += G.GetRowEntries(r)[j] * u[G.GetRowColumns(r)[j]];
      }
      const auto d = rhs[r];
      const auto v = std::abs(value - d);
      if (v > violation) {
        violation = v;
        imposed = d;
      }
      ok = (v <= 1e-6 * std::abs(d) + 1e-8) ? ok : 0;
    };
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the tied quantities are recovered from the solution gathered in the
      // global true dof numbering: the global true dof numbering is the
      // prefix sum of the local true sizes in process order
      auto& fespace = fed.getFiniteElementSpace<true>();
      const auto ltdof = u.Size();
      const auto nranks = getMPISize(fespace.GetComm());
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    fespace.GetComm());
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto p = 0; p != nranks; ++p) {
        displs[p] = total;
        total += counts[p];
      }
      auto u_glob = mfem::Vector(total);
      MPI_Allgatherv(
          u.GetData(), ltdof, mfem::MPITypeMap<real>::mpi_type,
          u_glob.GetData(), counts.data(), displs.data(),
          mfem::MPITypeMap<real>::mpi_type, fespace.GetComm());
      if (G != nullptr) {
        for (int r = 0; r != G->Height(); ++r) {
          check_row(*G, r, u_glob, c.getGlobalRowsRHS());
        }
      }
      // the processes owning the rows compute the violations: they are
      // reduced so that all the processes agree on the result
      auto all = violation;
      MPI_Allreduce(&violation, &all, 1,
                    mfem::MPITypeMap<real>::mpi_type, MPI_MAX,
                    fespace.GetComm());
      violation = all;
      auto all_imposed = imposed;
      MPI_Allreduce(&imposed, &all_imposed, 1,
                    mfem::MPITypeMap<real>::mpi_type, MPI_MAX,
                    fespace.GetComm());
      imposed = all_imposed;
      auto all_ok = ok;
      MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, fespace.GetComm());
      ok = all_ok;
    } else
#endif /* MFEM_USE_MPI */
    {
      if (G != nullptr) {
        for (int r = 0; r != G->Height(); ++r) {
          check_row(*G, r, u, c.getGlobalRowsRHS());
        }
      }
    }
    getOutputStream() << "global rows violation: " << violation
                      << " (imposed value: " << imposed << ")\n";
    check(ok != 0, "the global row of the tie constraint is not enforced");
  }  // end of checkTieEnforcement

  template <bool parallel>
  static void checkContactFrictionExtraRows(Context& ctx,
                                            const TestParameters& parameters) {
    using namespace mfem_mgis;
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                           ctx, buildMesh<parallel>(),
                           Parameters{{"FiniteElementFamily", "H1"},
                                      {"FiniteElementOrder", 1},
                                      {"UnknownsSize", 2}}) |
                       or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, real{1}) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the top of the block is prescribed: pressed down during the first time
    // step and sheared during the second one. The block is held by the
    // contact and by the friction of the foundation: no other boundary
    // condition is required
    for (int i = 0; i != 2; ++i) {
      p.addBoundaryCondition(
          ctx,
          std::make_unique<UniformDirichletBoundaryCondition>(
              fed, 3, i,
              [i](const real t) {
                const auto mo = motionAt(t);
                return i == 0 ? mo.shear : mo.press;
              })) |
          or_die;
    }
    // the contact is prescribed on the bottom boundary of the block, which
    // lies on the rigid plane y = 0, with Coulomb friction resolved by the
    // interior point method (issue #599, scope 1), enforced by Lagrange
    // multipliers
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(Strategy::LagrangeMultipliers);
    contact->setFrictionModel(
        ctx,
        dict{{"Coulomb",
              dict{{"Method", "InteriorPoint"},
                   {"FrictionCoefficient", 0.3}}}}) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        ctx, [](const real, const real y, const real) { return y; },
        [](const real, const real, const real) { return real{0}; },
        [](const real, const real, const real) { return real{1}; }) |
        or_die;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // the horizontal displacements of two nodes owned by distinct processes
    // are tied through a global row, see issue #572: on the extra rows path
    // of the parallel coupled KKT system, the row is split into its local
    // and remote parts and the friction unknowns of the contact follow the
    // multiplier rows of each process in the interleaved ordering
    const auto [coord_a, coord_b] = selectTiedNodes<parallel>(fed);
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        fed,
        std::vector<GlobalRowTieConstraint::Row>{
            GlobalRowTieConstraint::Row{
                .nodes = {GlobalRowTieConstraint::TiedNode{coord_a.first,
                                                           coord_a.second,
                                                           1.0},
                          GlobalRowTieConstraint::TiedNode{coord_b.first,
                                                           coord_b.second,
                                                           -1.0}},
                .d_final = 0.0}});
    tie_c->setStrategy(Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    p.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the test requires the global row to span several processes, else
      // the remote part of the row and the off-diagonal assembly of the
      // coupled KKT system would not be exercised
      auto local = (tie->maxOwners() >= 2) ? 1 : 0;
      auto any = 0;
      MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      check(any != 0, "the global row does not span several processes");
    }
#endif /* MFEM_USE_MPI */
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-8},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 30}}) |
        or_die;
    // degrees of freedom and positions of the nodes of the contact boundary
    auto& implementation = p.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    auto nodes = std::vector<std::array<int, 2>>{};
    for (int n = 0; n != fespace.GetNDofs(); ++n) {
      auto dofs = std::array<int, 2>{};
      for (int i = 0; i != 2; ++i) {
        dofs[i] = fespace.DofToVDof(n, i);
        if constexpr (parallel) {
          dofs[i] = fespace.GetLocalTDofNumber(dofs[i]);
        }
      }
      if ((dofs[0] >= 0) && (std::abs(positions[dofs[1]]) < 1e-12)) {
        nodes.push_back(dofs);
      }
    }
    constexpr const auto nbsteps = size_type{2};
    for (size_type i = 0; i != nbsteps; ++i) {
      const auto t = static_cast<real>(i);
      const auto dt = real{1};
      const auto r = p.solve(ctx, t, dt);
      if (!r.status) {
        std::cerr << "ContactFrictionExtraRowsTest: the resolution failed at "
                     "step "
                  << i << ": " << ctx.getErrorMessage() << std::endl;
      }
      check(static_cast<bool>(r.status), "the resolution failed");
      // the contact and the friction laws at each contacted node, and the
      // engagement of the friction: the worst ratio of the tangential force
      // to the Coulomb bound over the contacted nodes, which must be close
      // to one at the end of the shearing step, else the friction would not
      // be engaged
      const auto& u = p.getUnknowns(ets);
      auto nodal_forces = mfem::Vector(u.Size());
      implementation.Mult(u, nodal_forces);
      auto normal = mfem::Vector(2);
      normal = 0.0;
      normal[1] = 1.0;
      const auto eps = real{1e-7};
      auto success = true;
      auto ratio = real{0};
      for (const auto& dofs : nodes) {
        auto position = mfem::Vector(2);
        auto force = mfem::Vector(2);
        for (int j = 0; j != 2; ++j) {
          position[j] = positions[dofs[j]] + u[dofs[j]];
          force[j] = nodal_forces[dofs[j]];
        }
        const auto gap = position * normal;
        const auto normal_force = force * normal;
        // contact: no penetration, non-negative normal force, complementarity
        success = success && (gap > -eps) && (normal_force > -eps) &&
                  ((gap < eps) || (normal_force < eps));
        // friction: the tangential force is bounded by the Coulomb bound
        auto tangential = force;
        tangential.Add(-(tangential * normal), normal);
        const auto bound = real{0.3} * normal_force;
        success = success && (tangential.Norml2() < bound + eps);
        if (bound > eps) {
          ratio = std::max(ratio, tangential.Norml2() / bound);
        }
      }
      check(isTrueOnAllProcesses(fed, success),
            "the contact and friction laws are not satisfied");
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &ratio, 1,
                      mfem::MPITypeMap<real>::mpi_type, MPI_MAX, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      getOutputStream() << "step " << (i + 1) << ": worst tangential force "
                        << "over the Coulomb bound: " << ratio << "\n";
      if (i + 1 == nbsteps) {
        check(ratio > real{0.5},
              "the friction is not engaged at the end of the shearing step");
        // the tie constraint is enforced and the Lagrange multipliers are
        // finite: this exercises the recovery path, which skips the extra
        // rows of the constraints, see issue #572
        checkTieEnforcement<parallel>(p, *tie);
        mfem::Vector lambda;
        if (!p.getConstraintMultipliers(ctx, lambda)) {
          mgis::raise("ContactFrictionExtraRowsTest: cannot recover the "
                      "Lagrange multipliers: " +
                      std::string{ctx.getErrorMessage()});
        }
        for (auto k = 0; k != lambda.Size(); ++k) {
          check(std::isfinite(lambda(k)),
                "the Lagrange multipliers must be finite");
        }
      }
      p.update(ctx) | or_die;
    }
  }  // end of checkContactFrictionExtraRows

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkContactFrictionExtraRows<parallel>(ctx, parameters);
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    execute<true>(ctx, parameters);
#endif /* MFEM_USE_MPI */
  } else {
    execute<false>(ctx, parameters);
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}