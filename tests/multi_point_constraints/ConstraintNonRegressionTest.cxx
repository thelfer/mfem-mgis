/*!
 * \file   tests/multi_point_constraints/ConstraintNonRegressionTest.cxx
 * \brief  Non-regression tests of the enforcement of the multi-point
 * constraints, of the prediction and of the convergence criteria.
 *
 * Each check describes the defect it covers. The checks run in sequential and
 * in parallel computations, on any number of processes, unless they are
 * restricted to one of them. A process which does not take the same decision
 * as the other ones makes the test hang: a timeout is thus associated with it.
 * \date   25/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief boundaries of the unit square
  constexpr auto bottom = size_type{1};
  constexpr auto right = size_type{2};
  constexpr auto top = size_type{3};
  constexpr auto left = size_type{4};
  constexpr auto inner = size_type{5};

  //! \brief report the failure of a check
  static bool failure(Context& ctx, const std::string& msg) {
    getErrorStream() << msg << "\n" << ctx.getErrorMessage() << "\n";
    return false;
  }  // end of failure

  //! \brief definition of the mesh of the unit square
  struct MeshParameters {
    //! \brief number of cells in each direction
    int number_of_cells = 4;
    /*!
     * \brief if true, the processes are associated with vertical strips: the
     * top boundary is shared by all of them. If false, the first process is
     * associated with the left half of the square and the right half is split
     * horizontally: the top boundary is only shared by the first and the last
     * processes
     */
    bool shared_top = true;
    /*!
     * \brief if true, an inner boundary is added at the middle of the square.
     * The elements of its two halves have opposite orientations
     */
    bool inner_boundary = false;
  };  // end of struct MeshParameters

  /*!
   * \brief unit square made of quadrangles
   * \param[in] p: parameters
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(const MeshParameters& p) {
    const auto nc = p.number_of_cells;
    auto m = mfem::Mesh::MakeCartesian2D(nc, nc, mfem::Element::QUADRILATERAL);
    if (p.inner_boundary) {
      for (int i = 0; i != nc; ++i) {
        const auto v = (nc / 2) * (nc + 1) + i;
        const auto direct = i < nc / 2;
        m.AddBdrElement(
            new mfem::Segment(direct ? v : v + 1, direct ? v + 1 : v, inner));
      }
      // the boundary is bent, as the normals would cancel at the node shared by
      // its two halves otherwise
      m.GetVertex((nc / 2) * (nc + 1) + nc / 2)[1] += 0.1;
      m.FinalizeTopology();
      m.Finalize();
      m.SetAttributes();
    }
    if constexpr (parallel) {
#ifdef MFEM_USE_MPI
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        if (p.shared_top || (n == 1)) {
          partition[i] = std::min(n - 1, static_cast<int>(n * x[0]));
        } else {
          partition[i] =
              (x[0] < 0.5) ? 0 : 1 + static_cast<int>((n - 1) * x[1]);
        }
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
#endif /* MFEM_USE_MPI */
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
  }  // end of buildMesh

  //! \brief a plane strain problem on the unit square
  template <bool parallel>
  struct Problem {
    /*!
     * \param[in, out] c: execution context
     * \param[in] library: library of the behaviours
     * \param[in] behaviour: name of the behaviour
     * \param[in] young_modulus: Young' modulus
     * \param[in] solver_parameters: parameters replacing the default ones
     * \param[in] mesh_parameters: definition of the mesh
     */
    Problem(Context& c,
            const std::string& library,
            const std::string& behaviour = "SaintVenantKirchhoffElasticityV2",
            const real young_modulus = 200e9,
            const Parameters& solver_parameters = {},
            const MeshParameters& mesh_parameters = {})
        : ctx(c),
          or_die(c.getFatalFailureHandler()),
          fed(construct<FiniteElementDiscretization>(
                  c,
                  buildMesh<parallel>(mesh_parameters),
                  Parameters{{"FiniteElementFamily", "H1"},
                             {"FiniteElementOrder", 1},
                             {"UnknownsSize", 2}}) |
              or_die),
          problem(construct<NonLinearEvolutionProblem>(
                      c, this->fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                  or_die) {
      // the reference amplitude is required by the `ElementaryResidual`
      // criterion
      this->problem.addBehaviourIntegrator(
          c, "Mechanics", 1, library, behaviour,
          Parameters{{"ReferenceThermodynamicForceAmplitude",
                      Parameters{{"Value", 1e-3 * young_modulus}}}}) |
          or_die;
      auto& m = this->problem.getMaterial(c, 1, 0) | or_die;
      for (auto* const s : {&m.s0, &m.s1}) {
        if (behaviour == "IsotropicLinearElasticity") {
          // null Lame coefficient, hence null Poisson ratio
          mgis::behaviour::setMaterialProperty(c, *s, "FirstLameCoefficient",
                                               0) |
              or_die;
          mgis::behaviour::setMaterialProperty(c, *s, "ShearModulus",
                                               young_modulus / 2) |
              or_die;
        } else {
          mgis::behaviour::setMaterialProperty(c, *s, "YoungModulus",
                                               young_modulus) |
              or_die;
          mgis::behaviour::setMaterialProperty(c, *s, "PoissonRatio", 0.3) |
              or_die;
        }
        mgis::behaviour::setExternalStateVariable(c, *s, "Temperature",
                                                  293.15) |
            or_die;
      }
      this->setDirectLinearSolver();
      if (solver_parameters.begin() == solver_parameters.end()) {
        this->problem.setSolverParameters(
            c, {{"VerbosityLevel", -1},
                {"RelativeTolerance", 1e-10},
                {"AbsoluteTolerance", 1e-10 * young_modulus},
                {"MaximumNumberOfIterations", 15}}) |
            or_die;
      } else {
        this->problem.setSolverParameters(c, solver_parameters) | or_die;
      }
    }  // end of Problem
    //! \brief use a direct linear solver
    void setDirectLinearSolver() {
      const auto* const n = parallel ? "MUMPSSolver" : "UMFPackSolver";
      this->problem.setLinearSolver(this->ctx, n, {}) | this->or_die;
    }
    //! \brief use a prediction
    void setPrediction() {
      this->problem.setPredictionPolicy(
          {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    }
    //! \brief impose a component of the displacement of a boundary
    void impose(
        const size_type b,
        const size_type c,
        std::function<real(const real)> f = [](const real) noexcept {
          return real{};
        }) {
      this->problem.addBoundaryCondition(
          this->ctx, make_unique<UniformDirichletBoundaryCondition>(
                         this->ctx, this->fed, b, c, f) |
                         or_die) |
          or_die;
    }
    //! \brief impose a pressure on a boundary
    void press(const size_type b, std::function<real(const real)> f) {
      this->problem.addBoundaryCondition(
          this->ctx, make_unique<UniformImposedPressureBoundaryCondition>(
                         this->ctx, this->fed, b, f, true) |
                         or_die) |
          or_die;
    }
    //! \brief add a constraint given by its name
    void constrain(const char* const n,
                   const size_type b,
                   const char* const s) {
      this->problem.addBoundaryCondition(
          this->ctx, n, Parameters{{"Boundary", b}, {"Strategy", s}}) |
          or_die;
    }
    /*!
     * \return the identifier of the local true degree of freedom associated
     * with a node, or -1 if this process does not own it
     * \param[in] x: first coordinate of the node
     * \param[in] y: second coordinate of the node
     * \param[in] c: component
     */
    int getDegreeOfFreedom(const real x, const real y, const int c) const {
      const auto& fespace =
          this->fed.template getFiniteElementSpace<parallel>();
      const auto& mesh = this->fed.template getMesh<parallel>();
      for (int i = 0; i != mesh.GetNV(); ++i) {
        const auto* const v = mesh.GetVertex(i);
        if (std::hypot(v[0] - x, v[1] - y) < 1e-8) {
          if constexpr (parallel) {
            return fespace.GetLocalTDofNumber(fespace.DofToVDof(i, c));
          } else {
            return fespace.DofToVDof(i, c);
          }
        }
      }
      return -1;
    }  // end of getDegreeOfFreedom
    //! \return the number of true degrees of freedom of this process
    int getNumberOfUnknowns() const {
      return this->fed.template getFiniteElementSpace<parallel>()
          .GetTrueVSize();
    }
    //! \return the total number of true degrees of freedom
    int getGlobalNumberOfUnknowns() const {
      const auto& fespace =
          this->fed.template getFiniteElementSpace<parallel>();
      if constexpr (parallel) {
        return static_cast<int>(fespace.GlobalTrueVSize());
      } else {
        return fespace.GetTrueVSize();
      }
    }
    //! \return the displacement of a node, the same on all the processes
    real getDisplacement(const real x, const real y, const int c) {
      const auto i = this->getDegreeOfFreedom(x, y, c);
      auto u = (i < 0) ? real{} : this->problem.getUnknowns(ets)[i];
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &u, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_SUM, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      return u;
    }  // end of getDisplacement
    //! \brief execution context
    Context& ctx;
    //! \brief failure handler
    decltype(std::declval<Context&>().getFatalFailureHandler()) or_die;
    //! \brief finite element discretization
    FiniteElementDiscretization fed;
    //! \brief nonlinear evolution problem
    NonLinearEvolutionProblem problem;
  };  // end of struct Problem

  //! \brief constraint defined by explicit rows
  struct RowsConstraint : ConstraintBase {
    //! \brief a row: columns and coefficients
    using Row = std::vector<std::pair<int, real>>;
    /*!
     * \param[in] n: number of columns
     * \param[in] s: strategy
     */
    RowsConstraint(const int n, const Strategy s) : columns(n), matrix(0, n) {
      this->matrix.Finalize();
      this->starts.Append(0);
      this->setStrategy(s);
    }
    //! \brief define the unique local row of the constraint
    void setLocalRow(const Row& r, const real v) {
      this->matrix = mfem::SparseMatrix(1, this->columns);
      for (const auto& [j, c] : r) {
        this->matrix.Add(0, j, c);
      }
      this->matrix.Finalize();
      this->starts.SetSize(2);
      this->starts[0] = 0;
      this->starts[1] = 1;
      this->rhs.SetSize(1);
      this->rhs = v;
    }
    //! \brief define several local rows: columns, coefficients and values
    void setRows(const std::vector<Row>& rows, const std::vector<real>& v) {
      this->matrix = mfem::SparseMatrix(rows.size(), this->columns);
      for (size_t r = 0; r != rows.size(); ++r) {
        for (const auto& [j, c] : rows[r]) {
          this->matrix.Add(r, j, c);
        }
      }
      this->matrix.Finalize();
      this->starts.SetSize(rows.size() + 1);
      for (size_t r = 0; r != rows.size(); ++r) {
        this->starts[r] = r;
      }
      this->starts[rows.size()] = rows.size();
      this->rhs.SetSize(rows.size());
      for (size_t r = 0; r != rows.size(); ++r) {
        this->rhs[r] = v[r];
      }
    }
    /*!
     * \brief define the global rows of the constraint owned by this process
     * \param[in] n: global number of degrees of freedom
     * \param[in] r: the row owned by this process, empty if there is none
     * \param[in] v: imposed value
     */
    void setGlobalRow(const int n, const Row& r, const real v) {
      const auto nr = r.empty() ? 0 : 1;
      this->global_rows = std::make_unique<mfem::SparseMatrix>(nr, n);
      for (const auto& [j, c] : r) {
        this->global_rows->Add(0, j, c);
      }
      this->global_rows->Finalize();
      this->global_rhs.SetSize(nr);
      this->global_rhs = v;
    }
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override {
      return this->matrix;
    }
    const mfem::Array<int>& getRowStarts() const noexcept override {
      return this->starts;
    }
    const mfem::Vector& getConstraintRHS() const noexcept override {
      return this->rhs;
    }
    OptionalReference<const mfem::SparseMatrix> getGlobalRows()
        const noexcept override {
      return this->global_rows.get();
    }
    const mfem::Vector& getGlobalRowsRHS() const noexcept override {
      return this->global_rhs;
    }
    bool updateConstraintValue(Context&, const real t) noexcept override {
      if (this->update_rows) {
        this->update_rows(*this, t);
      }
      return true;
    }
    bool refreshConstraintRows(Context&,
                               const mfem::Vector& u) noexcept override {
      if (this->refresh_rows) {
        this->refresh_rows(*this, u);
      }
      return true;
    }
    //! \brief function modifying the rows with the time, if any
    std::function<void(RowsConstraint&, const real)> update_rows;
    //! \brief function modifying the rows with the unknowns, if any
    std::function<void(RowsConstraint&, const mfem::Vector&)> refresh_rows;

   private:
    int columns;
    mfem::SparseMatrix matrix;
    mfem::Array<int> starts;
    mfem::Vector rhs;
    std::unique_ptr<mfem::SparseMatrix> global_rows;
    mfem::Vector global_rhs;
  };  // end of struct RowsConstraint

  /*!
   * \brief add a constraint made of one global row, owned by the process which
   * owns the first degree of freedom of the row
   * \param[in, out] p: problem
   * \param[in] s: strategy
   * \param[in] row: nodes, components and coefficients
   * \param[in] v: imposed value
   */
  template <bool parallel>
  static void addGlobalRow(
      Problem<parallel>& p,
      const Strategy s,
      const std::vector<std::pair<std::tuple<real, real, int>, real>>& row,
      const real v) {
    auto r = RowsConstraint::Row{};
    auto owner = false;
    for (const auto& [node, c] : row) {
      const auto i = p.getDegreeOfFreedom(std::get<0>(node), std::get<1>(node),
                                          std::get<2>(node));
      owner = owner || (r.empty() && (i >= 0));
      auto j = i;
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        const auto& fespace = p.fed.template getFiniteElementSpace<true>();
        j = (i < 0) ? -1 : i + static_cast<int>(fespace.GetMyTDofOffset());
        MPI_Allreduce(MPI_IN_PLACE, &j, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      r.push_back({j, c});
    }
    auto constraint =
        std::make_unique<RowsConstraint>(p.getNumberOfUnknowns(), s);
    constraint->setGlobalRow(p.getGlobalNumberOfUnknowns(),
                             owner ? r : RowsConstraint::Row{}, v);
    p.problem.addBoundaryCondition(p.ctx, std::move(constraint)) | p.or_die;
  }  // end of addGlobalRow

  /*!
   * \brief two identical rows: the multiplier rows are linearly dependent,
   * the coupled KKT system is singular and the resolution used to fail with
   * the generic message "did not converge". The failure is now diagnosed:
   * the error message names the constraint involved in the dependence. In
   * parallel computations, MUMPS aborts the process when the coupled system
   * is singular, hence an iterative linear solver is used
   */
  template <bool parallel>
  static bool checkDependentMultiplierRows(Context& ctx,
                                           const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    p.impose(bottom, 0);
    p.impose(bottom, 1);
    p.press(right, [](const real t) noexcept { return 1e3 * t; });
    auto constraint = std::make_unique<RowsConstraint>(
        p.getNumberOfUnknowns(), Strategy::LagrangeMultipliers);
    // each process imposes two identical rows on the first degree of freedom
    // of the top boundary which it owns: with the partition of the test mesh,
    // every process owns one
    auto d = -1;
    for (auto k = 0; (k != 5) && (d < 0); ++k) {
      d = p.getDegreeOfFreedom(0.25 * k, 1.0, 1);
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the decision to skip the check must be the same on all the processes,
      // else the collective calls of the resolution would not be synchronized
      d = isTrueOnAllProcesses(MPI_COMM_WORLD, d >= 0) ? d : -1;
    }
#endif /* MFEM_USE_MPI */
    if (d < 0) {
      return true;
    }
    constraint->setRows({RowsConstraint::Row{{d, 1.0}},
                         RowsConstraint::Row{{d, 1.0}}},
                        {0.0, 0.0});
    if (!p.problem.addBoundaryCondition(p.ctx, std::move(constraint))) {
      return failure(ctx, "dependent rows: constraint rejected");
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // MUMPS aborts the process when the coupled system is singular: an
      // iterative solver is used to reach the failure paths of the solver
      if (!p.problem.setLinearSolver(p.ctx, "GMRESSolver", {})) {
        return failure(ctx, "dependent rows: GMRESSolver rejected");
      }
    }
#endif /* MFEM_USE_MPI */
    if (p.problem.solve(p.ctx, 0, 1)) {
      return failure(ctx, "dependent rows: resolution succeeded?!");
    }
    const auto msg = p.ctx.getErrorMessage();
    if (msg.find("linearly dependent") == std::string::npos) {
      return failure(ctx,
                     "dependent rows: the dependence is not diagnosed: " + msg);
    }
    return true;
  }  // end of checkDependentMultiplierRows

  /*!
   * \brief the imposed displacement does not vanish at the beginning of the
   * first time step: the prediction used to ignore it, and the residual, which
   * vanishes on these degrees of freedom, did not detect the error
   */
  template <bool parallel>
  static bool checkConstantImposedDisplacement(Context& ctx,
                                               const std::string& library) {
    auto success = true;
    for (const std::string s : {"", "Elimination", "LagrangeMultipliers"}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.setPrediction();
      p.impose(bottom, 1);
      p.impose(top, 1, [](const real) noexcept { return 1e-3; });
      if (s.empty()) {
        p.impose(left, 0);
      } else {
        p.constrain("ImposedNormalDisplacement", left, s.c_str());
      }
      if (!p.problem.solve(ctx, 0, 1)) {
        success = failure(ctx, "constant imposed displacement: no convergence");
        continue;
      }
      const auto u = p.getDisplacement(0.5, 1, 1);
      if (!(std::abs(u - 1e-3) < 1e-12)) {
        success =
            failure(ctx, "constant imposed displacement: " + std::to_string(u) +
                             " instead of 1e-3");
      }
    }
    return success;
  }  // end of checkConstantImposedDisplacement

  /*!
   * \brief a Dirichlet boundary condition added after the first resolution
   * used to be ignored
   */
  template <bool parallel>
  static bool checkBoundaryConditionAddedBetweenTwoSteps(
      Context& ctx, const std::string& library) {
    auto success = true;
    for (const std::string s : {"", "Elimination", "LagrangeMultipliers"}) {
      for (const auto prediction : {false, true}) {
        auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
        if (prediction) {
          p.setPrediction();
        }
        p.impose(bottom, 1);
        p.press(right, [](const real t) noexcept { return 1e6 * t; });
        if (s.empty()) {
          p.impose(left, 0);
        } else {
          p.constrain("ImposedNormalDisplacement", left, s.c_str());
        }
        if (!p.problem.solve(ctx, 0, 1)) {
          return failure(ctx, "added boundary condition: first step");
        }
        p.problem.update(ctx) | p.or_die;
        p.impose(top, 1, [](const real t) noexcept { return 1e-3 * (t - 1); });
        if (!p.problem.solve(ctx, 1, 1)) {
          success = failure(ctx, "added boundary condition: second step");
          continue;
        }
        const auto u = p.getDisplacement(0.5, 1, 1);
        if (!(std::abs(u - 1e-3) < 1e-12)) {
          success =
              failure(ctx, "added boundary condition: " + std::to_string(u) +
                               " instead of 1e-3");
        }
      }
    }
    return success;
  }  // end of checkBoundaryConditionAddedBetweenTwoSteps

  /*!
   * \brief the characteristic stiffnesses of the multiplier rows change with
   * the solution. The matrices of the coupled system used to be rebuilt by the
   * processes which detected this change only, which blocked the computation if
   * some processes own no multiplier row.
   * Both strategies must give the same displacement
   */
  template <bool parallel>
  static bool checkEvolvingStiffness(Context& ctx, const std::string& library) {
    for (const auto prediction : {false, true}) {
      for (const auto shared : {true, false}) {
        auto displacements = std::vector<real>{};
        for (const auto* const s : {"Elimination", "LagrangeMultipliers"}) {
          auto p = Problem<parallel>{
              ctx,   library, "SaintVenantKirchhoffElasticityV2",
              200e9, {},      MeshParameters{.shared_top = shared}};
          if (prediction) {
            p.setPrediction();
          }
          p.impose(bottom, 0);
          p.impose(bottom, 1);
          p.constrain("UniformNormalDisplacement", top, s);
          p.press(top, [](const real t) noexcept { return 5e9 * t; });
          p.press(right, [](const real t) noexcept { return -5e9 * t; });
          for (size_type i = 0; i != 3; ++i) {
            if (!p.problem.solve(ctx, i, 1)) {
              return failure(ctx, "evolving stiffness: no convergence");
            }
            p.problem.update(ctx) | p.or_die;
          }
          displacements.push_back(p.getDisplacement(1, 1, 1));
          displacements.push_back(p.getDisplacement(0, 1, 1));
        }
        for (const auto u : displacements) {
          if (!(std::abs(u - displacements[0]) <
                1e-8 * std::abs(displacements[0]))) {
            return failure(ctx, "evolving stiffness: invalid displacement");
          }
        }
      }
    }
    return true;
  }  // end of checkEvolvingStiffness

  /*!
   * \brief a residual which is not a number used to be accepted by the
   * `ElementaryResidual` criterion, and to abort the parallel computations with
   * MUMPS. The step must fail, and the next one must succeed after a revert
   */
  template <bool parallel>
  static bool checkResidualNotANumber(Context& ctx,
                                      const std::string& library) {
    auto success = true;
    const auto tolerances =
        Parameters{{"RelativeTolerance", 1e-10}, {"AbsoluteTolerance", 1}};
    for (const std::string criterion : {"L2", "ElementaryResidual"}) {
      // with a non linear behaviour, the jacobian is not finite either: MUMPS
      // aborts the computation if it is used
      auto p = Problem<parallel>{
          ctx, library, "SaintVenantKirchhoffElasticityV2", 200e9,
          Parameters{
              {"VerbosityLevel", -1},
              {"MaximumNumberOfIterations", 5},
              {"ConvergenceCriterion", Parameters{{criterion, tolerances}}}}};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      p.press(top, [](const real t) noexcept {
        return t < 1.5 ? 1e6 * t : std::numeric_limits<real>::quiet_NaN();
      });
      if (!p.problem.solve(ctx, 0, 1)) {
        return failure(ctx, criterion + ": first step");
      }
      p.problem.update(ctx) | p.or_die;
      if (p.problem.solve(ctx, 1, 1)) {
        success = failure(ctx, criterion + ": residual which is not a number");
      }
      std::ignore = ctx.getErrorMessage();
      p.problem.revert(ctx) | p.or_die;
      if (!p.problem.solve(ctx, 1, 0.25)) {
        success = failure(ctx, criterion + ": step after the failure");
      }
    }
    return success;
  }  // end of checkResidualNotANumber

  /*!
   * \brief `revert` must restore the active set of the beginning of the time
   * step: it used to empty it, and the retry failed if the contact was needed
   * to hold the structure
   */
  template <bool parallel>
  static bool checkRevertOfTheActiveSet(Context& ctx,
                                        const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    p.impose(bottom, 0);
    p.impose(bottom, 1);
    p.press(right, [](const real t) noexcept { return 1e6 * t; });
    // a plane which goes down until t = 1, then up
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        p.fed, std::vector<size_type>{top});
    contact->defineRigidBodyOuterSurface(
        ctx,
        [](const real, const real y, const real t) noexcept {
          return 1 - 1e-3 * (t < 1.5 ? t : -t) - y;
        },
        [](const real, const real, const real) noexcept { return real{}; },
        [](const real, const real, const real) noexcept { return real{-1}; }) |
        p.or_die;
    auto fracture = std::make_unique<FractureSurfaceConstraint>(
        p.fed, std::vector<size_type>{left});
    const auto& c1 = *contact;
    const auto& c2 = *fracture;
    p.problem.addBoundaryCondition(ctx, std::move(contact)) | p.or_die;
    p.problem.addBoundaryCondition(ctx, std::move(fracture)) | p.or_die;
    const auto number_of_rows = [&c1, &c2] {
      return std::pair{c1.getConstraintMatrix().Height(),
                       c2.getConstraintMatrix().Height()};
    };
    if (!p.problem.solve(ctx, 0, 1)) {
      return failure(ctx, "revert of the active set: first step");
    }
    const auto expected = number_of_rows();
    auto active = std::array<int, 2>{expected.first, expected.second};
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, active.data(), 2, MPI_INT, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    if ((active[0] == 0) || (active[1] == 0)) {
      return failure(ctx, "revert of the active set: no active row");
    }
    p.problem.update(ctx) | p.or_die;
    std::ignore = p.problem.solve(ctx, 1, 1);
    std::ignore = ctx.getErrorMessage();
    p.problem.revert(ctx) | p.or_die;
    auto success = number_of_rows() == expected;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      success = isTrueOnAllProcesses(MPI_COMM_WORLD, success);
    }
#endif /* MFEM_USE_MPI */
    return success || failure(ctx, "the active set is not restored by revert");
  }  // end of checkRevertOfTheActiveSet

  /*!
   * \brief the global rows are only supported by the Lagrange multipliers: they
   * used to be silently ignored if the constraint was enforced by elimination
   */
  template <bool parallel>
  static bool checkGlobalRowsWithElimination(Context& ctx,
                                             const std::string& library) {
    auto success = true;
    for (const auto s :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      addGlobalRow(p, s, {{{1, 1, 0}, 1}}, 1e-3);
      const auto converged = bool(p.problem.solve(ctx, 0, 1));
      if (s == Strategy::Elimination) {
        if (converged) {
          success = failure(ctx, "global rows accepted by the elimination");
        }
        std::ignore = ctx.getErrorMessage();
      } else if ((!converged) ||
                 (!(std::abs(p.getDisplacement(1, 1, 0) - 1e-3) < 1e-12))) {
        success = failure(ctx, "global row not satisfied");
      }
    }
    return success;
  }  // end of checkGlobalRowsWithElimination

  /*!
   * \brief the coefficients of a row which depend on the time used to be
   * ignored after the first time step in the absence of prediction
   */
  template <bool parallel>
  static bool checkEvolvingRows(Context& ctx, const std::string& library) {
    auto success = true;
    for (const auto s :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      p.press(top, [](const real) noexcept { return 1e8; });
      const auto i = p.getDegreeOfFreedom(1, 1, 0);
      const auto j = p.getDegreeOfFreedom(1, 1, 1);
      auto c = std::make_unique<RowsConstraint>(p.getNumberOfUnknowns(), s);
      if (i >= 0) {
        // cos(t) * u_x + sin(t) * u_y = 0
        c->update_rows = [i, j](RowsConstraint& r, const real t) {
          r.setLocalRow({{i, std::cos(t)}, {j, std::sin(t)}}, 0);
        };
        c->update_rows(*c, 0);
      }
      p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
      for (const auto t : {0, 1, 2}) {
        if (!p.problem.solve(ctx, t, 1)) {
          return failure(ctx, "evolving rows: no convergence");
        }
        const auto ux = p.getDisplacement(1, 1, 0);
        const auto uy = p.getDisplacement(1, 1, 1);
        const auto e = std::cos(t + 1) * ux + std::sin(t + 1) * uy;
        if (!(std::abs(e) < 1e-10 * std::hypot(ux, uy))) {
          success = failure(ctx, "evolving rows: constraint not satisfied");
        }
        p.problem.update(ctx) | p.or_die;
      }
    }
    return success;
  }  // end of checkEvolvingRows

  /*!
   * \brief a constraint defined outside the library, which linearizes its row
   * at each estimate of the unknowns without reporting it, must be satisfied:
   * its refreshed row used to be ignored
   */
  template <bool parallel>
  static bool checkRowsDependingOnTheUnknowns(Context& ctx,
                                              const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    p.impose(left, 0);
    p.impose(left, 1);
    const auto i = p.getDegreeOfFreedom(1, 1, 0);
    const auto j = p.getDegreeOfFreedom(1, 1, 1);
    auto c = std::make_unique<RowsConstraint>(p.getNumberOfUnknowns(),
                                              Strategy::LagrangeMultipliers);
    // the upper right corner stays at a unit distance of the point (1.4, 2)
    if (i >= 0) {
      c->refresh_rows = [i, j](RowsConstraint& r, const mfem::Vector& u) {
        const auto x = u[i] - 0.4;
        const auto y = u[j] - 1;
        const auto d = std::hypot(x, y);
        r.setLocalRow({{i, x / d}, {j, y / d}},
                      (x * u[i] + y * u[j]) / d - (d - 1));
      };
      auto u = mfem::Vector(p.getNumberOfUnknowns());
      u = real{};
      c->refresh_rows(*c, u);
    }
    p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
    if (!p.problem.solve(ctx, 0, 1)) {
      return failure(ctx, "rows depending on the unknowns: no convergence");
    }
    const auto d = std::hypot(p.getDisplacement(1, 1, 0) - 0.4,
                              p.getDisplacement(1, 1, 1) - 1);
    if (!(std::abs(d - 1) < 1e-10)) {
      return failure(ctx,
                     "rows depending on the unknowns: constraint not "
                     "satisfied");
    }
    return true;
  }  // end of checkRowsDependingOnTheUnknowns

  /*!
   * \brief a constraint enforced by Lagrange multipliers acting on a degree of
   * freedom of a constraint enforced by elimination, which ties the processes:
   * the resolution used not to converge in parallel computations. If the row is
   * implied by the eliminated constraint, the linear solver used to abort
   */
  template <bool parallel>
  static bool checkRowsOnEliminatedDegreesOfFreedom(
      Context& ctx, const std::string& library) {
    auto success = true;
    for (const auto redundant : {false, true}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      p.press(right, [](const real t) noexcept { return 1e6 * t; });
      p.constrain("UniformNormalDisplacement", top, "Elimination");
      if (redundant) {
        addGlobalRow(p, Strategy::LagrangeMultipliers,
                     {{{0, 1, 1}, 1}, {{1, 1, 1}, -1}}, 0);
      } else {
        addGlobalRow(p, Strategy::LagrangeMultipliers, {{{1, 1, 1}, 1}}, 1e-3);
      }
      const auto converged = bool(p.problem.solve(ctx, 0, 1));
      if (redundant) {
        if (converged) {
          success = failure(ctx, "redundant row accepted");
        }
        std::ignore = ctx.getErrorMessage();
      } else if ((!converged) ||
                 (!(std::abs(p.getDisplacement(0, 1, 1) - 1e-3) < 1e-12)) ||
                 (!(std::abs(p.getDisplacement(1, 1, 1) - 1e-3) < 1e-12))) {
        success = failure(ctx, "row on an eliminated degree of freedom");
      }
    }
    return success;
  }  // end of checkRowsOnEliminatedDegreesOfFreedom

  /*!
   * \brief a global row acting on a degree of freedom handled by a Dirichlet
   * boundary condition is refused. In parallel computations, it used to be
   * accepted if this degree of freedom was owned by another process, and the
   * imposed displacement was not satisfied
   */
  template <bool parallel>
  static bool checkGlobalRowOnDirichletDegreeOfFreedom(
      Context& ctx, const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity", 200e9,
                               Parameters{{"VerbosityLevel", -1},
                                          {"RelativeTolerance", 1e-8},
                                          {"AbsoluteTolerance", 1},
                                          {"MaximumNumberOfIterations", 50}}};
    p.impose(bottom, 0);
    p.impose(bottom, 1);
    addGlobalRow(p, Strategy::LagrangeMultipliers,
                 {{{1, 1, 0}, 1}, {{0, 0, 0}, -1}}, 1e-3);
    if (p.problem.solve(ctx, 0, 1)) {
      return failure(ctx, "global row acting on a Dirichlet degree of freedom");
    }
    std::ignore = ctx.getErrorMessage();
    return true;
  }  // end of checkGlobalRowOnDirichletDegreeOfFreedom

  /*!
   * \brief a Dirichlet boundary condition added between two steps acts on a
   * degree of freedom of a global row. The construction of the data of the
   * constraints fails, first in the prediction, and must fail again in a
   * resolution without prediction: the previous data must not be used
   */
  template <bool parallel>
  static bool checkFailureOfTheConstructionInThePrediction(
      Context& ctx, const std::string& library) {
    auto success = true;
    // without prediction first, the change of the Dirichlet boundary conditions
    // must be detected by the solver
    for (const auto prediction_first : {true, false}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      addGlobalRow(p, Strategy::LagrangeMultipliers, {{{1, 1, 0}, 1}}, 1e-3);
      if (!p.problem.solve(ctx, 0, 1)) {
        return failure(ctx, "failure of the construction: first step");
      }
      p.problem.update(ctx) | p.or_die;
      p.impose(top, 0);
      for (const auto prediction : {prediction_first, !prediction_first}) {
        p.problem.setPredictionPolicy(
            {.strategy =
                 prediction
                     ? PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION
                     : PredictionStrategy::DEFAULT_PREDICTION});
        if (p.problem.solve(ctx, 1, 1)) {
          success = failure(ctx, std::string{"failure of the construction: "} +
                                     (prediction ? "with" : "without") +
                                     " prediction");
        }
        std::ignore = ctx.getErrorMessage();
      }
    }
    return success;
  }  // end of checkFailureOfTheConstructionInThePrediction

  /*!
   * \brief the linear solver fails in a prediction, which already built the
   * data of the constraints with new rows. A resolution without prediction, for
   * a smaller time step whose rows are the ones of the previous step, must not
   * use these data, even if `revert` has not been called
   */
  template <bool parallel>
  static bool checkFailureOfTheLinearSolverInThePrediction(
      Context& ctx, const std::string& library) {
    auto success = true;
    for (const auto s :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      p.press(top, [](const real) noexcept { return 1e8; });
      const auto i = p.getDegreeOfFreedom(1, 1, 0);
      const auto j = p.getDegreeOfFreedom(1, 1, 1);
      auto c = std::make_unique<RowsConstraint>(p.getNumberOfUnknowns(), s);
      if (i >= 0) {
        // u_x + 0.5 * u_y = 0, then u_x - 0.5 * u_y = 0
        c->update_rows = [i, j](RowsConstraint& r, const real t) {
          r.setLocalRow({{i, 1}, {j, t < 1.75 ? 0.5 : -0.5}}, 0);
        };
        c->update_rows(*c, 0);
      }
      p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
      if (!p.problem.solve(ctx, 0, 1)) {
        return failure(ctx, "failure of the linear solver: first step");
      }
      p.problem.update(ctx) | p.or_die;
      p.setPrediction();
      p.problem.setLinearSolver(ctx, "GMRESSolver",
                                {{"RelativeTolerance", 1e-14},
                                 {"AbsoluteTolerance", 0.},
                                 {"MaximumNumberOfIterations", 1}}) |
          p.or_die;
      if (p.problem.solve(ctx, 1, 1)) {
        return failure(ctx, "the linear solver should fail");
      }
      std::ignore = ctx.getErrorMessage();
      p.setDirectLinearSolver();
      p.problem.setPredictionPolicy(
          {.strategy = PredictionStrategy::DEFAULT_PREDICTION});
      if (!p.problem.solve(ctx, 1, 0.5)) {
        success = failure(ctx, "failure of the linear solver: second step");
        continue;
      }
      const auto ux = p.getDisplacement(1, 1, 0);
      const auto uy = p.getDisplacement(1, 1, 1);
      if (!(std::abs(ux + 0.5 * uy) < 1e-10 * std::hypot(ux, uy))) {
        success = failure(ctx,
                          "failure of the linear solver: the constraint "
                          "is not satisfied");
      }
    }
    return success;
  }  // end of checkFailureOfTheLinearSolverInThePrediction

  /*!
   * \brief all the degrees of freedom are imposed by the constraints: the
   * prediction used to give an empty system to the linear solver
   */
  static bool checkPredictionWithoutFreeUnknown(Context& ctx,
                                                const std::string& library) {
    auto p =
        Problem<false>{ctx,   library, "IsotropicLinearElasticity",
                       200e9, {},      MeshParameters{.number_of_cells = 1}};
    p.setPrediction();
    for (const auto b : {bottom, right, top, left}) {
      p.constrain("ImposedNormalDisplacement", b, "Elimination");
    }
    return bool(p.problem.solve(ctx, 0, 1)) ||
           failure(ctx, "prediction without free unknown");
  }  // end of checkPredictionWithoutFreeUnknown

  /*!
   * \brief a gap which is not a number is refused, and a gap function which is
   * refused must not modify the gaps
   */
  template <bool parallel>
  static bool checkInvalidGaps(Context& ctx, const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    p.impose(bottom, 0);
    p.impose(bottom, 1);
    p.press(top, [](const real) noexcept { return -1e8; });
    auto c = std::make_unique<FractureSurfaceConstraint>(
        p.fed, std::vector<size_type>{top});
    // the first gap function gives a large gap at the first nodes, then throws.
    // The second one is not a number at one node
    auto n = 0;
    const auto throwing = [&n](const real, const real, const real) {
      if (++n == 2) {
        throw std::runtime_error("invalid gap");
      }
      return real{1};
    };
    const auto not_a_number = [](const real x, const real, const real) {
      return std::abs(x - 0.5) < 1e-8 ? std::numeric_limits<real>::quiet_NaN()
                                      : real{1};
    };
    auto accepted = c->addGap(ctx, throwing) && (n >= 2);
    const auto nan_accepted = c->addGap(ctx, not_a_number);
    // the node is owned by one process
    auto refused = !nan_accepted;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      refused = isTrueOnAnyProcess(MPI_COMM_WORLD, refused);
    }
#endif /* MFEM_USE_MPI */
    std::ignore = ctx.getErrorMessage();
    if (accepted || (!refused)) {
      return failure(ctx, "invalid gap accepted");
    }
    if constexpr (parallel) {
      // the gaps are not the same on all the processes
      return true;
    }
    p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
    if (!p.problem.solve(ctx, 0, 1)) {
      return failure(ctx, "refused gaps: no convergence");
    }
    for (const auto x : {0., 0.25, 0.5, 0.75, 1.}) {
      if (p.getDisplacement(x, 1, 1) > 1e-10) {
        return failure(ctx, "a refused gap function modified the gaps");
      }
    }
    return true;
  }  // end of checkInvalidGaps

  /*!
   * \brief a contact which cannot be built on one process only, as the centre
   * of the circle is a node of the boundary: all the processes must refuse it,
   * and must be able to add another constraint
   */
  template <bool parallel>
  static bool checkInvalidRigidBody(Context& ctx, const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    const auto add = [&p, &ctx](const real y) {
      return p.problem.addBoundaryCondition(
          ctx, "RigidBodyUnilateralContact",
          Parameters{
              {"Boundary", top},
              {"Body",
               Parameters{{"Circle",
                           Parameters{{"Center", std::vector<Parameter>{0., y}},
                                      {"Radius", 0.5}}}}}});
    };
    if (add(1)) {
      return failure(ctx, "a contact which cannot be built is accepted");
    }
    std::ignore = ctx.getErrorMessage();
    return add(1.5) || failure(ctx, "valid contact refused");
  }  // end of checkInvalidRigidBody

  /*!
   * \brief the definition of the rigid body of a contact fails on one process
   * only: all the processes must be informed of it, as they would not take the
   * same decision otherwise
   */
  template <bool parallel>
  static bool checkInvalidRigidBodyDefinition(Context& ctx,
                                              const std::string& library) {
    auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
    auto c = RigidBodyUnilateralContact{p.fed, std::vector<size_type>{top}};
    auto refused = !c.defineRigidBody(
        ctx, std::make_unique<CircleRigidBody2D>(
                 makePoint<2>(0., 1.), 0.5,
                 RigidBodyMotion2D(makePoint<2>(0., 0.), makeVector<2>(0., 0.),
                                   0., 0.)));
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      refused = isTrueOnAllProcesses(MPI_COMM_WORLD, refused);
    }
#endif /* MFEM_USE_MPI */
    std::ignore = ctx.getErrorMessage();
    return refused || failure(ctx, "invalid rigid body accepted");
  }  // end of checkInvalidRigidBodyDefinition

  /*!
   * \brief contact with a body whose radius is large compared to the
   * displacements: the round-off errors on the distances to this body used to
   * prevent the active set from stabilizing
   */
  template <bool parallel>
  static bool checkContactWithALargeBody(Context& ctx,
                                         const std::string& library) {
    constexpr auto R = real{1000};
    for (const auto s :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      for (const auto x : {0.4, 0.5, 0.63}) {
        auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
        p.impose(bottom, 0);
        p.impose(bottom, 1);
        auto c = std::make_unique<RigidBodyUnilateralContact>(
            p.fed, std::vector<size_type>{top});
        c->setStrategy(s);
        c->defineRigidBody(
            ctx, std::make_unique<CircleRigidBody2D>(
                     makePoint<2>(0., 0.), R,
                     RigidBodyMotion2D(makePoint<2>(x, 1 + R),
                                       makeVector<2>(0., -1e-3), 0., 0.))) |
            p.or_die;
        p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
        if (!p.problem.solve(ctx, 0, 1)) {
          return failure(ctx, "contact with a large body: no convergence");
        }
        for (const auto xn : {0., 0.25, 0.5, 0.75, 1.}) {
          const auto d = std::hypot(xn + p.getDisplacement(xn, 1, 0) - x,
                                    p.getDisplacement(xn, 1, 1) - R + 1e-3);
          if (!(std::abs(d - R) < 1e-10)) {
            return failure(ctx, "contact with a large body: invalid gap");
          }
        }
      }
    }
    return true;
  }  // end of checkContactWithALargeBody

  /*!
   * \brief the contact normal follows the motion of the rigid body under
   * the finite strain hypothesis, which is the default: a flat punch
   * rotating about a point of the contacted boundary tilts during the time
   * step, and the exposed rows must carry the normal at the end of the time
   * step, not the normal at the initial time. Under the small strain
   * hypothesis, the normal is frozen at its initial evaluation
   */
  template <bool parallel>
  static bool checkContactNormalFollowsMotion(Context& ctx,
                                              const std::string& library) {
    // the punch turns by pi/8 about the point (0.5, 1) during the time step
    // [0, 1]: its normal turns from (0, -1) to (sin(pi/8), -cos(pi/8))
    constexpr auto w = M_PI / 8;
    auto success = true;
    for (const auto small_strain : {false, true}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      p.impose(bottom, 0);
      p.impose(bottom, 1);
      auto c = std::make_unique<RigidBodyUnilateralContact>(
          p.fed, std::vector<size_type>{top});
      c->setSmallStrainHypothesis(small_strain);
      auto* const raw = c.get();
      c->defineRigidBody(
          ctx, std::make_unique<LineRigidBody2D>(
                   makePoint<2>(0., 0.), makePoint<2>(0., -1.),
                   RigidBodyMotion2D(makePoint<2>(0.5, 1.), makePoint<2>(0., 0.),
                                     0., w))) |
          p.or_die;
      p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
      if (!p.problem.solve(ctx, 0, 1)) {
        return failure(ctx, small_strain
                                  ? "frozen contact normal: no convergence"
                                  : "rotating punch: no convergence");
      }
      // the expected direction of the rows: the normal at the end of the
      // time step under the finite strain hypothesis, the normal at the
      // initial time under the small strain hypothesis
      const auto angle = small_strain ? 0.0 : w;
      const auto nx = std::sin(angle);
      const auto ny = -std::cos(angle);
      // each process checks the rows it owns: a row spans the two degrees of
      // freedom of one node of the top boundary and must be parallel to the
      // expected normal
      const auto& M = raw->getConstraintMatrix();
      auto checked = 0;
      for (const auto xn : {0., 0.25, 0.5, 0.75, 1.}) {
        const auto dx = p.getDegreeOfFreedom(xn, 1., 0);
        const auto dy = p.getDegreeOfFreedom(xn, 1., 1);
        if ((dx < 0) || (dy < 0)) {
          // the node is not owned by this process
          continue;
        }
        for (int r = 0; r != M.Height(); ++r) {
          auto vx = real{};
          auto vy = real{};
          auto found = false;
          for (int j = 0; j != M.RowSize(r); ++j) {
            const auto col = M.GetRowColumns(r)[j];
            const auto v = M.GetRowEntries(r)[j];
            if (col == dx) {
              vx = v;
              found = true;
            } else if (col == dy) {
              vy = v;
              found = true;
            }
          }
          if (!found) {
            continue;  // the row belongs to another node
          }
          const auto norm = std::hypot(vx, vy);
          // the row must be parallel to the expected normal: the components
          // of the normal which are only round-off errors are dropped, so a
          // missing component is a zero component
          if (!(std::abs(vx * ny - vy * nx) < 1e-8 * norm)) {
            success = failure(
                ctx, small_strain
                           ? "frozen contact normal: the row does not carry "
                             "the initial normal"
                           : "rotating punch: the row does not carry the "
                             "normal at the end of the time step");
            continue;
          }
          ++checked;
        }
      }
      // at least one row must have been checked: with the partition of the
      // test mesh, the left nodes of the top boundary penetrate the tilted
      // punch ... the decision must be the same on all the processes
      auto any_checked = checked != 0;
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        any_checked = isTrueOnAnyProcess(MPI_COMM_WORLD, any_checked);
      }
#endif /* MFEM_USE_MPI */
      if (!any_checked) {
        success = failure(ctx, "rotating punch: no active row");
      }
    }
    return success;
  }  // end of checkContactNormalFollowsMotion

  /*!
   * \brief the coordinates of the nodes of a plane boundary are subject to
   * round-off errors, as in the meshes generated by the usual tools: the
   * constraint used to be coupled to the tangential displacements, and to be
   * refused if they are also imposed
   */
  template <bool parallel>
  static bool checkRoundOffErrorsOnTheNormals(Context& ctx,
                                              const std::string& library) {
    auto success = true;
    for (const auto* const s : {"Elimination", "LagrangeMultipliers"}) {
      auto p = Problem<parallel>{ctx, library, "IsotropicLinearElasticity"};
      auto& mesh = p.fed.template getMesh<parallel>();
      for (int i = 0; i != mesh.GetNV(); ++i) {
        auto* const v = mesh.GetVertex(i);
        if (v[0] < 1e-8) {
          v[0] = 1e-16 * (1 + std::cos(10 * v[1]));
        }
      }
      p.impose(bottom, 1);
      p.press(top, [](const real) noexcept { return 1e6; });
      if (!p.problem.addBoundaryCondition(
              ctx, "ImposedNormalDisplacement",
              Parameters{{"Boundary", left}, {"Strategy", s}})) {
        success = failure(ctx, "round-off errors on the normals: refused");
        continue;
      }
      if ((!p.problem.solve(ctx, 0, 1)) ||
          (!(std::abs(p.getDisplacement(0, 0.5, 0)) < 1e-14)) ||
          (!(std::abs(p.getDisplacement(0.5, 1, 1) + 5e-6) < 1e-12))) {
        success = failure(ctx, "round-off errors on the normals");
      }
    }
    return success;
  }  // end of checkRoundOffErrorsOnTheNormals

  /*!
   * \brief the elements of an inner boundary have different orientations: the
   * normals of this boundary are not defined, and the results used to be wrong
   */
  template <bool parallel>
  static bool checkInconsistentOrientations(Context& ctx,
                                            const std::string& library) {
    auto success = true;
    for (const auto* const c :
         {"ImposedNormalDisplacement", "UniformNormalDisplacement"}) {
      auto p = Problem<parallel>{
          ctx,   library, "IsotropicLinearElasticity",
          200e9, {},      MeshParameters{.inner_boundary = true}};
      if (p.problem.addBoundaryCondition(ctx, c,
                                         Parameters{{"Boundary", inner}})) {
        success = failure(ctx, "inconsistent orientations accepted");
      }
      std::ignore = ctx.getErrorMessage();
      if (!p.problem.addBoundaryCondition(ctx, c,
                                          Parameters{{"Boundary", top}})) {
        success = failure(ctx, "outer boundary refused");
      }
    }
    return success;
  }  // end of checkInconsistentOrientations

  /*!
   * \brief the interior point resolution of the contact and of the friction
   * with a second constraint, held by one process only:
   *
   * - enforced by elimination away from the contact, its solution is the one of
   *   the augmented Lagrangian method. The residual used not to be projected,
   *   and the resolution failed;
   * - enforced by elimination on a node which comes into contact, it is
   * refused. The contact of this node used to be ignored;
   * - enforced by Lagrange multipliers, it is refused. The other processes used
   *   to wait forever.
   */
  template <bool parallel>
  static bool checkInteriorPointContactWithAnotherConstraint(
      Context& ctx, const std::string& library) {
    const auto solve = [&ctx, &library](Problem<parallel>& p,
                                        const std::string& method,
                                        const Strategy s, const real y) {
      p.impose(bottom, 0, [](const real t) noexcept { return 0.004 * t; });
      p.impose(bottom, 1, [](const real t) noexcept { return 0.01 * t; });
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          p.fed, std::vector<size_type>{top});
      contact->setStrategy(Strategy::LagrangeMultipliers);
      contact->setFrictionModel(
          ctx, Parameters{{"Coulomb", Parameters{{"FrictionCoefficient", 0.3},
                                                 {"Method", method}}}}) |
          p.or_die;
      contact->defineRigidBody(ctx,
                               std::make_unique<LineRigidBody2D>(
                                   makePoint<2>(0., 1.), makeVector<2>(0., -1.),
                                   std::optional<RigidBodyMotion2D>{})) |
          p.or_die;
      p.problem.addBoundaryCondition(ctx, std::move(contact)) | p.or_die;
      auto c = std::make_unique<RowsConstraint>(p.getNumberOfUnknowns(), s);
      const auto i = p.getDegreeOfFreedom(0.25, y, 0);
      const auto j = p.getDegreeOfFreedom(0.25, 0.25, 0);
      if ((i >= 0) && (j >= 0)) {
        c->setLocalRow({{i, 1.0}, {j, -1.0}}, 0.003);
      }
      p.problem.addBoundaryCondition(ctx, std::move(c)) | p.or_die;
      return static_cast<bool>(p.problem.solve(ctx, 0, 1));
    };
    constexpr auto elimination = Strategy::Elimination;
    const auto* const behaviour = "IsotropicLinearElasticity";
    // some processes may not have any node on the contact boundary
    for (const auto shared_top : {true, false}) {
      const auto mesh = MeshParameters{.shared_top = shared_top};
      auto reference = Problem<parallel>{ctx, library, behaviour, 1, {}, mesh};
      auto p = Problem<parallel>{ctx, library, behaviour, 1, {}, mesh};
      if (!solve(reference, "AugmentedLagrangian", elimination, 0.5)) {
        return failure(ctx, "contact with a tie: no convergence");
      }
      if (!solve(p, "InteriorPointContact", elimination, 0.5)) {
        return failure(ctx,
                       "interior point contact with a tie: no convergence");
      }
      for (const auto x : {0., 0.25, 0.5, 0.75, 1.}) {
        for (const auto y : {0.25, 0.5, 0.75, 1.}) {
          for (const auto c : {0, 1}) {
            if (std::abs(p.getDisplacement(x, y, c) -
                         reference.getDisplacement(x, y, c)) > 1e-9) {
              return failure(
                  ctx, "interior point contact with a tie: invalid result");
            }
          }
        }
      }
    }
    for (const auto& [s, y] : {std::pair{elimination, 1.},
                               std::pair{Strategy::LagrangeMultipliers, 0.5}}) {
      auto refused = Problem<parallel>{ctx, library, behaviour, 1};
      if (solve(refused, "InteriorPointContact", s, y)) {
        return failure(ctx,
                       "interior point contact: invalid constraint accepted");
      }
      if (ctx.getErrorMessage().find("the interior point contact resolution") ==
          std::string::npos) {
        return failure(ctx, "interior point contact: unexpected error");
      }
    }
    return true;
  }  // end of checkInteriorPointContactWithAnotherConstraint

  template <bool parallel>
  static bool execute(Context& ctx, const std::string& library) {
    // all the checks are executed, even if one of them fails
    auto success = true;
    const auto check = [&success](const char* const n, const bool b) {
      if (!b) {
        getErrorStream() << "- " << n << ": failed\n";
        success = false;
      }
    };
    check("constant imposed displacement",
          checkConstantImposedDisplacement<parallel>(ctx, library));
    check("dependent multiplier rows",
          checkDependentMultiplierRows<parallel>(ctx, library));
    check("boundary condition added between two steps",
          checkBoundaryConditionAddedBetweenTwoSteps<parallel>(ctx, library));
    check("evolving stiffness", checkEvolvingStiffness<parallel>(ctx, library));
    check("residual which is not a number",
          checkResidualNotANumber<parallel>(ctx, library));
    check("revert of the active set",
          checkRevertOfTheActiveSet<parallel>(ctx, library));
    check("global rows enforced by elimination",
          checkGlobalRowsWithElimination<parallel>(ctx, library));
    check("evolving rows", checkEvolvingRows<parallel>(ctx, library));
    check("rows depending on the unknowns",
          checkRowsDependingOnTheUnknowns<parallel>(ctx, library));
    check("rows on eliminated degrees of freedom",
          checkRowsOnEliminatedDegreesOfFreedom<parallel>(ctx, library));
    check("global row on a Dirichlet degree of freedom",
          checkGlobalRowOnDirichletDegreeOfFreedom<parallel>(ctx, library));
    check("failure of the construction in the prediction",
          checkFailureOfTheConstructionInThePrediction<parallel>(ctx, library));
    check("failure of the linear solver in the prediction",
          checkFailureOfTheLinearSolverInThePrediction<parallel>(ctx, library));
    check("invalid gaps", checkInvalidGaps<parallel>(ctx, library));
    check("invalid rigid body", checkInvalidRigidBody<parallel>(ctx, library));
    check("invalid definition of a rigid body",
          checkInvalidRigidBodyDefinition<parallel>(ctx, library));
    check("contact with a large body",
          checkContactWithALargeBody<parallel>(ctx, library));
    check("contact normal follows the motion",
          checkContactNormalFollowsMotion<parallel>(ctx, library));
    check("round-off errors on the normals",
          checkRoundOffErrorsOnTheNormals<parallel>(ctx, library));
    check("inconsistent orientations",
          checkInconsistentOrientations<parallel>(ctx, library));
    check(
        "interior point contact with another constraint",
        checkInteriorPointContactWithAnotherConstraint<parallel>(ctx, library));
    if constexpr (!parallel) {
      check("prediction without free unknown",
            checkPredictionWithoutFreeUnknown(ctx, library));
    }
    return success;
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  const char* library = nullptr;
  auto parallel = int{};
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&library, "-l", "--library", "Material library.");
  args.AddOption(&parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (library == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  auto success = true;
  {
    auto ctx = mgis::Context{};
#ifdef MFEM_USE_MPI
    if (parallel != 0) {
      success = mfem_mgis::unit_tests::execute<true>(ctx, library);
    } else {
      success = mfem_mgis::unit_tests::execute<false>(ctx, library);
    }
#else  /* MFEM_USE_MPI */
    success = mfem_mgis::unit_tests::execute<false>(ctx, library);
#endif /* MFEM_USE_MPI */
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
  }
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
