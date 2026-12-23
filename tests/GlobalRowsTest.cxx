/*!
 * \file   tests/GlobalRowsTest.cxx
 * \brief  Test of the global rows of the constraints enforced by Lagrange
 * multipliers, see issue #572. A global row is a constraint row whose
 * columns are numbered in the global true degrees of freedom and whose
 * columns span several processes: the enforcement splits it into its local
 * part, appended to the multiplier matrix, and its remote part, carried by
 * the parallel multiplier matrix as an off-diagonal entry of the coupled KKT
 * system. The test constraint ties the horizontal displacement of two nodes
 * of the mesh, `u_x(A) - u_x(B) = d(t)`, through a single global row emitted
 * on the process owning the node A. Two load cases are considered, on a unit
 * square in the hypothesis of plane strain, with lambda = mu = 1:
 *
 * - a compressive pressure p(t) is imposed on the top boundary
 *   (attribute 4), the normal displacement is constrained on the bottom and
 *   on the left boundaries through constraints enforced by elimination and
 *   the normal displacement is uniform on the top boundary through a
 *   constraint enforced by elimination, which is the eliminated coarse-row
 *   constraint of the mixed-strategy problem, and the tied displacement is
 *   imposed through the global row enforced by Lagrange multipliers. The
 *   right-hand side of the global row is the value taken by the tied
 *   quantity by the analytical solution of the associated linear elasticity
 *   problem,
 *
 *   ```
 *   u(x, y) = ( p(t) x / 8, -3 p(t) y / 8 )
 *   ```
 *
 *   hence the constraint is satisfied passively and the solution is compared
 *   with the analytical one. The prediction is exact for this linear problem:
 *   the Newton iterations converge at the first iteration.
 *
 * - the same problem without the uniform normal displacement constraint, and
 *   the tied displacement imposed through a right-hand side different from
 *   the value taken by the unconstrained solution: the constraint changes
 *   the solution. Its enforcement is checked directly: the tied quantity is
 *   recovered from the solution, gathered in the global true dof numbering,
 *   and compared with the imposed value.
 *
 * In both cases the global row spans two processes, which is checked, and
 * the Lagrange multipliers are finite.
 * \author Thomas Helfer
 * \date   23/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // magnitude of the imposed pressure at the end of the ramp
  constexpr const auto p_final = mfem_mgis::real(0.1);
  // the tied nodes: A lies on the right boundary (attribute 3) and B on the
  // top boundary (attribute 4). They are far apart in both directions, so
  // that any reasonable partition of the mesh between two processes splits
  // them
  constexpr const auto x_a = mfem_mgis::real(1.0);
  constexpr const auto y_a = mfem_mgis::real(0.25);
  constexpr const auto x_b = mfem_mgis::real(0.25);
  constexpr const auto y_b = mfem_mgis::real(1.0);
  // the value taken by the tied quantity u_x(A) - u_x(B) by the analytical
  // solution of the first load case at t = 1: imposing it makes the
  // constraint passive
  constexpr const auto d_passive = p_final * (x_a - x_b) / 8.0;
  // the value of the tied quantity in the second load case: the constraint
  // changes the solution
  constexpr const auto d_active = mfem_mgis::real(0.005);
  constexpr const auto nbsteps = mfem_mgis::size_type{10};

  /*!
   * \brief find the index of the mesh vertex located at the given coordinates
   * \param[in] mesh: mesh
   * \param[in] x: abscissa
   * \param[in] y: ordinate
   * \return the index of the vertex, -1 if no vertex is located at the given
   * coordinates
   */
  int findVertex(const mfem::Mesh& mesh, const mfem_mgis::real x,
                 const mfem_mgis::real y) {
    for (int i = 0; i != mesh.GetNV(); ++i) {
      const auto& v = mesh.GetVertex(i);
      if ((std::abs(v[0] - x) < 1e-10) && (std::abs(v[1] - y) < 1e-10)) {
        return i;
      }
    }
    return -1;
  }  // end of findVertex

  /*!
   * \brief a multi-point constraint tying the horizontal displacement of two
   * nodes of the mesh, exposed as a global row, see issue #572
   *
   * The constraint reads `u_x(A) - u_x(B) = d_final t`, where A and B are
   * two nodes identified by their coordinates and `d_final` is the value of
   * the right-hand side at t = 1. It has no local row: its single row is a
   * global row, whose columns are numbered in the global true degrees of
   * freedom and whose right-hand side is provided by `getGlobalRowsRHS`.
   *
   * The row is emitted on the process owning the node A, which is the owner
   * of the row, as required by `AbstractConstraint::getGlobalRows`. In
   * parallel computations, the process owning the node B broadcasts the
   * global true dof number of the node B, so that the row can carry a column
   * owned by another process.
   */
  struct GlobalRowTieConstraint : mfem_mgis::ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] x_a: abscissa of the node A
     * \param[in] y_a: ordinate of the node A
     * \param[in] x_b: abscissa of the node B
     * \param[in] y_b: ordinate of the node B
     * \param[in] d_final: value of the right-hand side at t = 1
     * \throws std::runtime_error if one of the two nodes does not exist on
     * the mesh
     */
    GlobalRowTieConstraint(const mfem_mgis::FiniteElementDiscretization& fed,
                           const mfem_mgis::real x_a,
                           const mfem_mgis::real y_a,
                           const mfem_mgis::real x_b,
                           const mfem_mgis::real y_b,
                           const mfem_mgis::real d_final)
        : d_final(d_final) {
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        auto& mesh = fed.getMesh<true>();
        auto& fespace = fed.getFiniteElementSpace<true>();
        const auto node_a = findVertex(mesh, x_a, y_a);
        const auto node_b = findVertex(mesh, x_b, y_b);
        // the global true dof number of the node B: the node is owned by
        // exactly one process, which broadcasts its number. All the
        // collective calls are performed even when a local check fails
        auto global_b = static_cast<HYPRE_BigInt>(-1);
        if (node_b >= 0) {
          global_b = fespace.GetGlobalTDofNumber(fespace.DofToVDof(node_b, 0));
        }
        auto all_b = global_b;
        const auto comm = fespace.GetComm();
        MPI_Allreduce(&global_b, &all_b, 1, HYPRE_MPI_BIG_INT, MPI_MAX, comm);
        auto found_a = 0;
        const auto local_a = (node_a >= 0) ? 1 : 0;
        MPI_Allreduce(&local_a, &found_a, 1, MPI_INT, MPI_MAX, comm);
        if ((found_a == 0) || (all_b < 0)) {
          throw std::runtime_error(
              "GlobalRowTieConstraint: the tied nodes were not found on the "
              "mesh");
        }
        if (node_a >= 0) {
          // this process owns the node A, hence the row
          const auto global_a =
              fespace.GetGlobalTDofNumber(fespace.DofToVDof(node_a, 0));
          this->global_rows = std::make_unique<mfem::SparseMatrix>(1, 2);
          this->global_rows->Add(0, static_cast<int>(global_a), 1.0);
          this->global_rows->Add(0, static_cast<int>(all_b), -1.0);
          this->global_rows->Finalize();
          this->global_rhs.SetSize(1);
          // the row spans several processes if and only if the node B is
          // owned by another process
          const auto my_offset = fespace.GetMyTDofOffset();
          const auto my_end = my_offset + fespace.GetTrueVSize();
          this->spans_processes = (all_b < my_offset) || (all_b >= my_end);
        }
#else
        throw std::runtime_error(
            "GlobalRowTieConstraint: unsupported parallel computations");
#endif /* MFEM_USE_MPI */
      } else {
        auto& mesh = fed.getMesh<false>();
        auto& fespace = fed.getFiniteElementSpace<false>();
        const auto node_a = findVertex(mesh, x_a, y_a);
        const auto node_b = findVertex(mesh, x_b, y_b);
        if ((node_a < 0) || (node_b < 0)) {
          throw std::runtime_error(
              "GlobalRowTieConstraint: the tied nodes were not found on the "
              "mesh");
        }
        // in sequential computations, the global and the local numberings
        // are merged
        this->global_rows = std::make_unique<mfem::SparseMatrix>(1, 2);
        this->global_rows->Add(0, fespace.DofToVDof(node_a, 0), 1.0);
        this->global_rows->Add(0, fespace.DofToVDof(node_b, 0), -1.0);
        this->global_rows->Finalize();
        this->global_rhs.SetSize(1);
      }
    }
    //! \brief value of the right-hand side at t = 1
    mfem_mgis::real d_final;
    //! \brief the constraint matrix is empty: the single row is a global row
    mfem::SparseMatrix constraint_matrix;
    //! \brief no block structure: the constraint has no local row
    mfem::Array<int> row_starts;
    //! \brief the right-hand side of the local rows: empty
    mfem::Vector constraint_rhs;
    //! \brief the global row, null if this process does not own it
    std::unique_ptr<mfem::SparseMatrix> global_rows;
    //! \brief right-hand side of the global row, empty if it is not owned
    mfem::Vector global_rhs;
    //! \brief true if the global row has a column owned by another process
    bool spans_processes = false;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override {
      return this->constraint_matrix;
    }  // end of getConstraintMatrix
    const mfem::Array<int>& getRowStarts() const noexcept override {
      return this->row_starts;
    }  // end of getRowStarts
    const mfem::Vector& getConstraintRHS() const noexcept override {
      return this->constraint_rhs;
    }  // end of getConstraintRHS
    [[nodiscard]] bool updateConstraintValue(
        mgis::Context& ctx, const mfem_mgis::real t) noexcept override {
      if (this->global_rows != nullptr) {
        this->global_rhs[0] = this->d_final * t;
      }
      return true;
    }  // end of updateConstraintValue
    const mfem::SparseMatrix* getGlobalRows() const noexcept override {
      return this->global_rows.get();
    }  // end of getGlobalRows
    const mfem::Vector& getGlobalRowsRHS() const noexcept override {
      return this->global_rhs;
    }  // end of getGlobalRowsRHS
    /*!
     * \brief get the flag stating whether the global row spans several
     * processes
     * \return true if the global row has a column owned by another process,
     * false otherwise: in sequential computations, the row is local
     */
    [[nodiscard]] bool spansProcesses() const noexcept {
      return this->spans_processes;
    }  // end of spansProcesses
    //! \brief destructor
    ~GlobalRowTieConstraint() override = default;
  };  // end of struct GlobalRowTieConstraint

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    return true;
  }  // end of addMaterial

  /*!
   * \brief return the L2 norm of the difference between the displacement and
   * the analytical solution, over all the processes
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \param[in] solution: analytical solution
   */
  mfem_mgis::real computeL2Error(
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      std::function<void(const mfem::Vector&, mfem::Vector&)> solution) {
    auto coefficient = mfem::VectorFunctionCoefficient(2, std::move(solution));
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    auto fed = problem.getFiniteElementDiscretization();
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      auto uh = mfem::ParGridFunction(&(fed.getFiniteElementSpace<true>()));
      uh.SetFromTrueDofs(u);
      return uh.ComputeL2Error(coefficient);
    }
#endif /* MFEM_USE_MPI */
    auto uh = mfem::GridFunction(&(fed.getFiniteElementSpace<false>()));
    uh.SetFromTrueDofs(u);
    return uh.ComputeL2Error(coefficient);
  }  // end of computeL2Error

  /*!
   * \brief check that the global row is enforced at the solution and that
   * the Lagrange multipliers are finite
   * \param[in] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \param[in] c: the constraint owning the global row
   * \return true on success
   */
  bool checkEnforcement(mgis::Context& ctx,
                        mfem_mgis::NonLinearEvolutionProblem& problem,
                        const mfem_mgis::unit_tests::TestParameters& parameters,
                        const GlobalRowTieConstraint& c) {
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    auto fed = problem.getFiniteElementDiscretization();
    const auto* const G = c.getGlobalRows();
    auto violation = mfem_mgis::real{0};
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the tied quantity is recovered from the solution gathered in the
      // global true dof numbering: the global true dof numbering is the
      // prefix sum of the local true sizes in process order
      auto& fespace = fed.getFiniteElementSpace<true>();
      const auto ltdof = u.Size();
      const auto nranks = mfem_mgis::getMPISize(fespace.GetComm());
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
      MPI_Allgatherv(u.GetData(), ltdof,
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
                     u_glob.GetData(), counts.data(), displs.data(),
                     mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
                     fespace.GetComm());
      if (G != nullptr) {
        auto value = mfem_mgis::real{0};
        for (int j = 0; j != G->RowSize(0); ++j) {
          value += G->GetRowEntries(0)[j] * u_glob[G->GetRowColumns(0)[j]];
        }
        violation = std::abs(value - c.getGlobalRowsRHS()[0]);
      }
      // the process owning the row computes the violation: it is reduced so
      // that all the processes agree on the result
      auto all = violation;
      MPI_Allreduce(&violation, &all, 1,
                    mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                    fespace.GetComm());
      violation = all;
    } else
#endif /* MFEM_USE_MPI */
    {
      if (G != nullptr) {
        auto value = mfem_mgis::real{0};
        for (int j = 0; j != G->RowSize(0); ++j) {
          value += G->GetRowEntries(0)[j] * u[G->GetRowColumns(0)[j]];
        }
        violation = std::abs(value - c.getGlobalRowsRHS()[0]);
      }
    }
    const auto d = std::abs(c.d_final);
    mfem_mgis::getOutputStream()
        << "global row violation: " << violation << " (imposed value: "
        << c.d_final << ")\n";
    if (violation > 1e-6 * d + 1e-10) {
      mfem_mgis::getErrorStream()
          << "the global row is not enforced: the violation is " << violation
          << "\n";
      return false;
    }
    // the Lagrange multipliers must be finite: this exercises the recovery
    // path, which skips the extra rows of the constraints, see issue #572
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream()
          << "cannot recover the Lagrange multipliers\n"
          << ctx.getErrorMessage() << "\n";
      return false;
    }
    for (auto k = 0; k != lambda.Size(); ++k) {
      if (!std::isfinite(lambda(k))) {
        mfem_mgis::getErrorStream()
            << "the Lagrange multipliers must be finite\n";
        return false;
      }
    }
    return true;
  }  // end of checkEnforcement

  /*!
   * \brief run one load case
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] d_final: value of the right-hand side of the global row at
   * t = 1
   * \param[in] check_analytical: true if the solution must be compared with
   * the analytical solution of the associated linear elasticity problem
   * \return true on success
   */
  bool runLoadCase(mgis::Context& ctx,
                   const mfem_mgis::unit_tests::TestParameters& parameters,
                   const mfem_mgis::real d_final,
                   const bool check_analytical) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver,
                      mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    // boundary condition: a uniform pressure is imposed on the top boundary
    // (attribute 4)
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 })) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the bottom boundary
    //   (attribute 1) and on the left boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed. They are enforced by
    //   elimination
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    if (check_analytical) {
      // - the normal displacement is uniform on the top boundary (attribute
      //   4). This is the eliminated coarse-row constraint of the
      //   mixed-strategy problem: its coarse coupling is part of the
      //   elimination operator, while the global row of the next constraint
      //   is part of the coupled KKT system, see issue #572
      auto uniform_c =
          mfem_mgis::ConstraintFactory::get().generate(
              ctx, "UniformNormalDisplacement",
              problem.getFiniteElementDiscretization(),
              mfem_mgis::Parameters{
                  {"Boundaries", mfem_mgis::list{4}},
                  {"Strategy", "Elimination"}}) |
          or_die;
      problem.addBoundaryCondition(ctx, std::move(uniform_c)) | or_die;
    }
    // - the horizontal displacement of the nodes A and B is tied through a
    //   global row, see issue #572. The constraint is enforced by Lagrange
    //   multipliers
    auto tie_c = std::make_unique<GlobalRowTieConstraint>(
        problem.getFiniteElementDiscretization(), x_a, y_a, x_b, y_b, d_final);
    tie_c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    auto* const tie = tie_c.get();
    problem.addBoundaryCondition(ctx, std::move(tie_c)) | or_die;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      // the test requires the global row to span several processes, else
      // the remote part of the row and the off-diagonal assembly of the
      // coupled KKT system would not be exercised
      auto local = tie->spansProcesses() ? 1 : 0;
      auto any = 0;
      MPI_Allreduce(&local, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (any == 0) {
        mfem_mgis::getErrorStream()
            << "the global row does not span several processes\n";
        return false;
      }
    }
#endif /* MFEM_USE_MPI */
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // the prediction takes the constraints into account, with their
    // strategies: for this linear problem the constrained prediction is the
    // exact solution of the constrained linear problem
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the prediction is exact: the Newton iterations converge at the first
      // iteration. The check is skipped in parallel computations, where the
      // iteration count is not comparable to the sequential one
      if ((parameters.parallel == 0) && (r.iterations != 0)) {
        mfem_mgis::getErrorStream()
            << "the prediction should take the constraints into account "
               "(number of Newton iterations: "
            << r.iterations << ")\n";
        return false;
      }
      // the global row is enforced and the Lagrange multipliers are finite
      if (!checkEnforcement(ctx, problem, parameters, *tie)) {
        return false;
      }
      if (check_analytical) {
        // comparing the solution with the analytical solution of the
        // associated linear elasticity problem for lambda = mu = 1: the
        // horizontal stress vanishes, the vertical stress on the top
        // boundary is -p, the horizontal strain is p / 8 and the vertical
        // strain is -3 p / 8
        const auto p = p_final * t;
        const auto err =
            computeL2Error(problem, parameters,
                           [p](const mfem::Vector& x,
                               mfem::Vector& v) noexcept {
                             v[0] = (p / 8.0) * x[0];
                             v[1] = -(3.0 * p / 8.0) * x[1];
                           });
        mfem_mgis::getOutputStream()
            << "step " << i + 1 << ": p = " << p
            << ", L2 error on the displacement: " << err << "\n";
        if (err > 1e-8 * p) {
          mfem_mgis::getErrorStream()
              << "the solution does not match the analytical one (L2 error: "
              << err << ")\n";
          return false;
        }
      }
    }
    return true;
  }  // end of runLoadCase

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  try {
    // the first load case: the global row is passive and the solution is the
    // analytical one; the problem mixes the eliminated coarse-row constraint
    // and the global row enforced by Lagrange multipliers
    success = runLoadCase(ctx, parameters, d_passive, true);
    // the second load case: the global row changes the solution and its
    // enforcement is checked directly
    success = runLoadCase(ctx, parameters, d_active, false) && success;
  } catch (const std::exception& e) {
    mfem_mgis::getErrorStream() << e.what() << "\n";
    success = false;
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}