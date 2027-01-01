/*!
 * \file   tests/multi_point_constraints/GlobalRowsGuardsTest.cxx
 * \brief  Test of the guards checking the global rows of the constraints
 * enforced by Lagrange multipliers, see issue #572.
 *
 * `ConstraintEnforcement::build` rejects malformed global rows:
 *
 * - a column outside the global true dof range;
 * - a degenerate (zero) row;
 * - a right-hand side whose size does not match the number of global rows;
 * - a local column acting on a degree of freedom handled by a Dirichlet
 *   boundary condition.
 *
 * These guards fire in sequential and parallel computations alike, hence the
 * test runs sequentially. A positive control checks that a well-formed global
 * row is accepted and enforced.
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief a multi-point constraint exposing malformed global rows, used to
   * check the guards of `ConstraintEnforcement::build`, see issue #572
   *
   * The constraint has no local row: its rows are global rows whose columns
   * are numbered in the global true degrees of freedom. The malformation is
   * selected by the constructor. The constraint is restricted to sequential
   * computations, where the global and the local numberings are merged.
   */
  struct GlobalRowTestCaseConstraint : mfem_mgis::ConstraintBase {
    //! \brief the malformation carried by the global rows
    enum class Malformation {
      //! \brief the global row is well formed: it ties two nodes
      None,
      //! \brief the global row carries a column outside the global true dof
      //! range
      OutOfRangeColumn,
      //! \brief the second global row is zero
      DegenerateRow,
      //! \brief the right-hand side has one entry too many
      RhsSizeMismatch,
      //! \brief the global row acts on a Dirichlet degree of freedom
      DirichletCollision
    };
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] m: malformation carried by the global rows
     * \throws std::runtime_error in parallel computations or if the mesh has
     * no suitable nodes
     */
    GlobalRowTestCaseConstraint(
        const mfem_mgis::FiniteElementDiscretization& fed,
        const Malformation m) {
      if (fed.describesAParallelComputation()) {
        throw std::runtime_error(
            "GlobalRowTestCaseConstraint: sequential computations only");
      }
      auto& mesh = fed.getMesh<false>();
      auto& fespace = fed.getFiniteElementSpace<false>();
      const auto N = static_cast<long long>(fespace.GetTrueVSize());
      // the two first nodes with a positive abscissa: their horizontal
      // displacement is free, as the control problem constrains the vertical
      // displacement of the bottom boundary and the horizontal displacement
      // of the left boundary
      auto nodes = std::vector<int>{};
      // the first node on the left boundary (abscissa zero): its horizontal
      // displacement is handled by a Dirichlet boundary condition
      auto left_node = -1;
      for (int i = 0; (i != mesh.GetNV()) && (nodes.size() != 2); ++i) {
        const auto& v = mesh.GetVertex(i);
        if (v[0] > 0) {
          nodes.push_back(i);
        }
        if ((left_node < 0) && (v[0] == 0)) {
          left_node = i;
        }
      }
      if ((nodes.size() != 2) || (left_node < 0)) {
        throw std::runtime_error(
            "GlobalRowTestCaseConstraint: the mesh has no suitable nodes");
      }
      const auto dof = [&fespace](const int node) {
        return static_cast<long long>(fespace.DofToVDof(node, 0));
      };
      const auto add_tie = [this, &fespace](const int r, const int node_a,
                                            const int node_b) {
        this->global_rows->Add(r, fespace.DofToVDof(node_a, 0), 1.0);
        this->global_rows->Add(r, fespace.DofToVDof(node_b, 0), -1.0);
      };
      // the columns are numbered in the global true dof numbering, hence the
      // matrix spans the global true dofs. The OutOfRangeColumn malformation
      // inserts the column N + 7, hence the matrix is wider than the global
      // true dof range, see AbstractConstraint::getGlobalRows. NOTE:
      // mfem::SparseMatrix checks that the inserted columns are smaller than
      // its width in debug computations only, see issue #572
      const auto width = static_cast<int>(N + 8);
      switch (m) {
        case Malformation::None:
          // one well-formed row tying the two nodes
          this->global_rows = std::make_unique<mfem::SparseMatrix>(1, width);
          add_tie(0, nodes[0], nodes[1]);
          this->global_rhs.SetSize(1);
          this->global_rhs[0] = 0.01;
          break;
        case Malformation::OutOfRangeColumn:
          // one row carrying a column outside the global true dof range
          this->global_rows = std::make_unique<mfem::SparseMatrix>(1, width);
          this->global_rows->Add(0, static_cast<int>(dof(nodes[0])), 1.0);
          this->global_rows->Add(0, static_cast<int>(N + 7), -1.0);
          this->global_rhs.SetSize(1);
          break;
        case Malformation::DegenerateRow:
          // one well-formed row and one zero row
          this->global_rows = std::make_unique<mfem::SparseMatrix>(2, width);
          add_tie(0, nodes[0], nodes[1]);
          this->global_rhs.SetSize(2);
          this->global_rhs[0] = 0.01;
          break;
        case Malformation::RhsSizeMismatch:
          // one well-formed row and a right-hand side with two entries
          this->global_rows = std::make_unique<mfem::SparseMatrix>(1, width);
          add_tie(0, nodes[0], nodes[1]);
          this->global_rhs.SetSize(2);
          this->global_rhs[0] = 0.01;
          break;
        case Malformation::DirichletCollision:
          // one row acting on the horizontal displacement of a node of the left
          // boundary, which is handled by a Dirichlet boundary condition
          this->global_rows = std::make_unique<mfem::SparseMatrix>(1, width);
          this->global_rows->Add(0, static_cast<int>(dof(left_node)), 1.0);
          this->global_rows->Add(0, static_cast<int>(dof(nodes[0])), -1.0);
          this->global_rhs.SetSize(1);
          break;
      }
      this->global_rows->Finalize();
    }  // end of constructor
    //! \brief the constraint matrix is empty: the rows are global rows
    mfem::SparseMatrix constraint_matrix;
    //! \brief the row starts: no block structure
    mfem::Array<int> row_starts;
    //! \brief the right-hand side of the local rows: empty
    mfem::Vector constraint_rhs;
    //! \brief the global rows
    std::unique_ptr<mfem::SparseMatrix> global_rows;
    //! \brief the right-hand side of the global rows
    mfem::Vector global_rhs;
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
        mgis::Context&, const mfem_mgis::real) noexcept override {
      return true;
    }  // end of updateConstraintValue
    mfem_mgis::OptionalReference<const mfem::SparseMatrix> getGlobalRows()
        const noexcept override {
      return this->global_rows.get();
    }  // end of getGlobalRows
    const mfem::Vector& getGlobalRowsRHS() const noexcept override {
      return this->global_rhs;
    }  // end of getGlobalRowsRHS
    //! \brief destructor
    ~GlobalRowTestCaseConstraint() override = default;
  };  // end of struct GlobalRowTestCaseConstraint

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
   * \brief build a nonlinear evolution problem on the mesh selected by the
   * test parameters
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return the problem, invalid on failure
   */
  std::optional<mfem_mgis::NonLinearEvolutionProblem> buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    return mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
               ctx,
               mfem_mgis::Parameters{
                   {"MeshFileName", parameters.mesh_file},
                   {"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", parameters.order},
                   {"UnknownsSize", dim},
                   {"NumberOfUniformRefinements", 0},  // faster for testing
                   {"Hypothesis", "PlaneStrain"},
                   {"NonLinearSolver",
                    mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                           mfem_mgis::Parameters{}}}},
                   {"Parallel", bool(parameters.parallel)}}) |
           or_die;
  }  // end of buildProblem

  /*!
   * \brief check that the problem carrying a malformed global row is rejected
   * by the enforcement and that the error message carries the expected
   * diagnostic
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] m: malformation carried by the global rows
   * \param[in] expected: substring the error message shall contain
   * \return true on success
   */
  bool checkRejection(mgis::Context& ctx,
                      const mfem_mgis::unit_tests::TestParameters& parameters,
                      const GlobalRowTestCaseConstraint::Malformation m,
                      const std::string& expected) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (m == GlobalRowTestCaseConstraint::Malformation::DirichletCollision) {
      // the horizontal displacement of the left boundary (attribute 2) is
      // prescribed: the global row of the constraint acts on one of these
      // degrees of freedom
      problem.addBoundaryCondition(
          ctx,
          mfem_mgis::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
              ctx, problem.getFiniteElementDiscretization(), 2, 0)) |
          or_die;
    }
    auto c = std::make_unique<GlobalRowTestCaseConstraint>(
        problem.getFiniteElementDiscretization(), m);
    c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    if (!problem.addBoundaryCondition(ctx, std::move(c))) {
      mfem_mgis::getErrorStream() << "the constraint should be accepted\n"
                                  << ctx.getErrorMessage() << "\n";
      return false;
    }
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    if (problem.solve(ctx, 0.0, 1.0)) {
      mfem_mgis::getErrorStream()
          << "the malformed global row should be rejected\n";
      return false;
    }
    const auto msg = ctx.getErrorMessage();
    if (msg.find(expected) == std::string::npos) {
      mfem_mgis::getErrorStream()
          << "the diagnostic should be found in the error message (" << expected
          << " not found in: " << msg << ")\n";
      return false;
    }
    mfem_mgis::getOutputStream()
        << "the malformed global row is rejected: " << msg << "\n";
    return true;
  }  // end of checkRejection

  /*!
   * \brief positive control: a well-formed global row is accepted and
   * enforced
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool checkControl(mgis::Context& ctx,
                    const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    // the normal displacement is constrained on the bottom boundary
    // (attribute 1) and on the left boundary (attribute 2), which removes
    // the rigid body modes
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    auto c = std::make_unique<GlobalRowTestCaseConstraint>(
        problem.getFiniteElementDiscretization(),
        GlobalRowTestCaseConstraint::Malformation::None);
    c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    if (!problem.addBoundaryCondition(ctx, std::move(c))) {
      mfem_mgis::getErrorStream()
          << "the well-formed global row should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      return false;
    }
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    if (!problem.solve(ctx, 0.0, 1.0)) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the nonlinear algorithm\n"
          << ctx.getErrorMessage() << "\n";
      return false;
    }
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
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
  }  // end of checkControl

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  using Malformation = GlobalRowTestCaseConstraint::Malformation;
  // a column outside the global true dof range is rejected
  success = checkRejection(ctx, parameters, Malformation::OutOfRangeColumn,
                           "outside the global true dof range");
  ctx.clearErrorMessages();
  // a degenerate global row is rejected
  success = checkRejection(ctx, parameters, Malformation::DegenerateRow,
                           "degenerate global row") &&
            success;
  ctx.clearErrorMessages();
  // a right-hand side whose size does not match the number of global rows is
  // rejected
  success = checkRejection(ctx, parameters, Malformation::RhsSizeMismatch,
                           "does not match the number of global rows") &&
            success;
  ctx.clearErrorMessages();
  // a global row acting on a Dirichlet degree of freedom is rejected
  success = checkRejection(ctx, parameters, Malformation::DirichletCollision,
                           "Dirichlet boundary conditions") &&
            success;
  ctx.clearErrorMessages();
  // positive control: a well-formed global row is accepted and enforced
  success = checkControl(ctx, parameters) && success;
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main