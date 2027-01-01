/*!
 * \file   tests/multi_point_constraints/ConstraintLocalityTest.cxx
 * \brief  Test of the guard ensuring that the rows of the constraints
 * enforced by Lagrange multipliers are processor-local in parallel
 * computations, see issue #572.
 *
 * The multiplier rows are interleaved with the degrees of freedom of the
 * process owning them, hence the columns of a multiplier row must lie in the
 * local true dof range `[0, N)`: a constraint whose constraint matrix carries
 * a column outside this range is rejected by `ConstraintEnforcement::build`,
 * which reports the offending constraint, row and column. The guard fires in
 * parallel computations only: in sequential computations the global and the
 * local numberings are merged.
 *
 * A positive control checks that a constraint whose rows are processor-local
 * is accepted and that the problem is solved.
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief a multi-point constraint whose constraint matrix carries a column
   * outside the local true dof range, see issue #572
   *
   * The first row is processor-local: it ties the two first local true
   * degrees of freedom. The second row carries the column specified by the
   * constructor, which is outside the local true dof range: the guard of
   * `ConstraintEnforcement::build` must reject the constraint and report the
   * offending row and column.
   */
  struct NonLocalRowConstraint : mfem_mgis::ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] bad_column: value of the column carried by the second row,
     * outside the local true dof range
     */
    NonLocalRowConstraint(const int bad_column) {
      // the matrix must span the columns 0 and 1 of the first row and the
      // offending column of the second one. NOTE: mfem::SparseMatrix checks
      // that the inserted columns are smaller than its width in debug
      // computations only, see issue #572
      const auto width = std::max(bad_column + 1, 2);
      this->constraint_matrix = mfem::SparseMatrix{2, width};
      this->constraint_matrix.Add(0, 0, 1.0);
      this->constraint_matrix.Add(0, 1, -1.0);
      this->constraint_matrix.Add(1, bad_column, 1.0);
      this->constraint_matrix.Finalize();
      this->constraint_rhs.SetSize(2);
    }
    //! \brief the constraint matrix
    mfem::SparseMatrix constraint_matrix;
    //! \brief the row starts: no block structure
    mfem::Array<int> row_starts;
    //! \brief the right-hand side of the constraint
    mfem::Vector constraint_rhs;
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
    //! \brief destructor
    ~NonLocalRowConstraint() override = default;
  };  // end of struct NonLocalRowConstraint

  /*!
   * \brief a multi-point constraint tying the horizontal displacement of two
   * nodes with a positive abscissa, used as a positive control: its rows are
   * processor-local
   *
   * The row is emitted on the first process only: it ties the horizontal
   * displacements of the two first local nodes whose abscissa is positive, so
   * that the tied degrees of freedom are not handled by the
   * `ImposedNormalDisplacement` constraints of the control problem, which
   * constrain the vertical displacement of the bottom boundary and the
   * horizontal displacement of the left boundary. The other processes emit no
   * row.
   */
  struct LocalTieConstraint : mfem_mgis::ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \throws std::runtime_error if the emitting process has no two nodes with
     * a positive abscissa
     */
    LocalTieConstraint(const mfem_mgis::FiniteElementDiscretization& fed) {
      const auto emit = [this](const mfem::Mesh& mesh,
                               const mfem::FiniteElementSpace& fespace) {
        auto nodes = std::vector<int>{};
        for (int i = 0; (i != mesh.GetNV()) && (nodes.size() != 2); ++i) {
          const auto& v = mesh.GetVertex(i);
          if (v[0] > 0) {
            nodes.push_back(i);
          }
        }
        if (nodes.size() != 2) {
          throw std::runtime_error(
              "LocalTieConstraint: no two nodes with a positive abscissa");
        }
        // the columns are numbered in the local true dof numbering, hence the
        // matrix spans the local true dofs, see ConstraintEnforcement::build.
        // NOTE: mfem::SparseMatrix checks that the inserted columns are
        // smaller than its width in debug computations only, see issue #572
        this->constraint_matrix = mfem::SparseMatrix{1, fespace.GetTrueVSize()};
        this->constraint_matrix.Add(0, fespace.DofToVDof(nodes[0], 0), 1.0);
        this->constraint_matrix.Add(0, fespace.DofToVDof(nodes[1], 0), -1.0);
        this->constraint_matrix.Finalize();
        this->constraint_rhs.SetSize(1);
        this->constraint_rhs[0] = 0.01;
      };
#ifdef MFEM_USE_MPI
      if (fed.describesAParallelComputation()) {
        auto& fespace = fed.getFiniteElementSpace<true>();
        if (mfem_mgis::getMPIRank(fespace.GetComm()) == 0) {
          emit(fed.getMesh<true>(), fespace);
        }
        return;
      }
#endif /* MFEM_USE_MPI */
      emit(fed.getMesh<false>(), fed.getFiniteElementSpace<false>());
    }  // end of constructor
    //! \brief the constraint matrix
    mfem::SparseMatrix constraint_matrix;
    //! \brief the row starts: no block structure
    mfem::Array<int> row_starts;
    //! \brief the right-hand side of the constraint
    mfem::Vector constraint_rhs;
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
    //! \brief destructor
    ~LocalTieConstraint() override = default;
  };  // end of struct LocalTieConstraint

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
   * \brief set the solver parameters of the problem
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool setSolver(mgis::Context& ctx,
                 mfem_mgis::NonLinearEvolutionProblem& problem,
                 const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return true;
  }  // end of setSolver

  /*!
   * \brief check that a constraint whose second row carries the given column
   * is rejected by the enforcement and that the diagnostic identifies the
   * offending constraint, row and column
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] bad_column: column carried by the second row of the constraint
   * matrix
   * \return true on success
   */
  bool checkNonLocalColumnRejected(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const int bad_column) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    auto c = std::make_unique<NonLocalRowConstraint>(bad_column);
    c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    if (!problem.addBoundaryCondition(ctx, std::move(c))) {
      mfem_mgis::getErrorStream() << "the constraint should be accepted\n"
                                  << ctx.getErrorMessage() << "\n";
      return false;
    }
    setSolver(ctx, problem, parameters) | or_die;
    if (problem.solve(ctx, 0.0, 1.0)) {
      mfem_mgis::getErrorStream() << "the constraint carrying the column "
                                  << bad_column << " should be rejected\n";
      return false;
    }
    const auto msg = ctx.getErrorMessage();
    const auto expected = "the constraint at index 0, row 1, has the column " +
                          std::to_string(bad_column);
    if (msg.find(expected) == std::string::npos) {
      mfem_mgis::getErrorStream()
          << "the diagnostic should carry the offending constraint, row and "
             "column ("
          << expected << " not found in: " << msg << ")\n";
      return false;
    }
    mfem_mgis::getOutputStream()
        << "the constraint carrying the column " << bad_column
        << " is rejected: " << msg << "\n";
    return true;
  }  // end of checkNonLocalColumnRejected

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
#ifdef MFEM_USE_MPI
  // the guard fires in parallel computations only
  if (parameters.parallel != 0) {
    // a column outside the local true dof range is rejected: the second row
    // of the constraint matrix carries a column which looks like a global
    // true dof number. NOTE: a negative column cannot be tested here, since
    // negative indices are the symmetry convention of mfem::SparseMatrix
    success = checkNonLocalColumnRejected(ctx, parameters, 100000);
    ctx.clearErrorMessages();
  } else
#endif /* MFEM_USE_MPI */
  {
    mfem_mgis::getOutputStream()
        << "the locality guard fires in parallel computations only: the "
           "negative cases were skipped\n";
  }
  // positive control: a constraint whose rows are processor-local is accepted
  // and the problem is solved
  {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    auto c = std::make_unique<LocalTieConstraint>(
        problem.getFiniteElementDiscretization());
    c->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    if (!problem.addBoundaryCondition(ctx, std::move(c))) {
      mfem_mgis::getErrorStream()
          << "the constraint with processor-local rows should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    } else {
      setSolver(ctx, problem, parameters) | or_die;
      if (!problem.solve(ctx, 0.0, 1.0)) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      } else {
        mfem::Vector lambda;
        if (!problem.getConstraintMultipliers(ctx, lambda)) {
          mfem_mgis::getErrorStream()
              << "cannot recover the Lagrange multipliers\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
        }
        for (auto k = 0; k != lambda.Size(); ++k) {
          if (!std::isfinite(lambda(k))) {
            mfem_mgis::getErrorStream()
                << "the Lagrange multipliers must be finite\n";
            success = false;
            break;
          }
        }
      }
    }
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main