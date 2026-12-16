/*!
 * \file   UnitTestingUtilities.hxx
 * \brief  This file declares some utilities shared by the unit tests
 * \author Thomas Helfer
 * \date   08/04/2021
 */

#ifndef LIB_MFEM_MGIS_UNITTESTINGUTILITIES_HXX
#define LIB_MFEM_MGIS_UNITTESTINGUTILITIES_HXX

#include <vector>
#include <fstream>
#include <string_view>
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/AbstractConstraint.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief parameters of the unit tests
  struct TestParameters {
    //! \brief mesh file
    const char* mesh_file = nullptr;
    //! \brief name of the behaviour
    const char* behaviour = nullptr;
    //! \brief material library
    const char* library = nullptr;
    //! \brief reference file, no comparison if empty. Not null, since
    //! mfem::OptionsParser::PrintUsage stops at the first null string
    const char* reference_file = "";
    //! \brief reference file for the Lagrange multipliers of the multi-point
    //! constraints, no comparison if empty
    const char* lambda_reference_file = "";
    //! \brief name of the internal state variable to be post-processed
    const char* isv_name = nullptr;
    //! \brief identifier of the linear solver
    int linearsolver = 0;
    //! \brief name of the nonlinear solver
    const char* nonlinear_solver = "ConstrainedNewton";
    //! \brief enforcement strategy of the multi-point constraints
    const char* constraint_strategy = "Elimination";
    //! \brief finite element order
    int order = 1;
    //! \brief serial if 0, parallel if 1
    int parallel = 0;
    //! \brief Coulomb friction resolution method of the friction tests; an
    //! empty string lets the test use its own default method
    const char* friction_method = "";
    //! \brief regularization parameter smoothing the Coulomb friction cone; a
    //! non-positive value lets the test use its own default
    real friction_regularization = 0.0;
    //! \brief tangential stiffness of the elastic tangential interface of the
    //! PrimalDualActiveSet method; a non-positive value lets the test use its
    //! own default
    real friction_tangential_stiffness = 0.0;
    //! \brief fixed-point acceleration of the outer iteration of the
    //! AugmentedLagrangian method; an empty string lets the test use its own
    //! default (no acceleration)
    const char* friction_acceleration = "";
    //! \brief Anderson method order (number of stored iterates combined) of the
    //! UAnderson acceleration; a non positive value lets the test use its own
    //! default
    int friction_anderson_method_order = 0;
    //! \brief Anderson alternance order (mixing period) of the UAnderson
    //! acceleration; a non positive value lets the test use its own default
    int friction_anderson_alternance = 0;
    //! \brief relative tolerance on the motion of the lagged reaction of the
    //! outer Uzawa iteration of the AugmentedLagrangian method; a non positive
    //! value lets the test use its own default (1e-9)
    real friction_uzawa_tolerance = 0.0;
    //! \brief acceleration trigger of the selected acceleration algorithm; a
    //! non positive value lets the algorithm use its own default
    int friction_acceleration_trigger = 0;
    //! \brief acceleration period of the selected acceleration algorithm; a
    //! non positive value lets the algorithm use its own default
    int friction_acceleration_period = 0;
    //! \brief acceleration degeneracy scale of the selected acceleration
    //! algorithm; a non positive value lets the algorithm use its own default
    real friction_acceleration_epsilon = 0.0;
    //! \brief number of time steps; a non positive value lets the test use its
    //! own default
    int nbsteps = 0;
    //! \brief relative tolerance on the L2 norm of the residual, i.e. the
    //! convergence criterion of the non linear solver; a non positive value
    //! lets the test use its own default
    real relative_tolerance = 0.0;
    //! \brief enable the profiling of the solver sections
    bool profile = false;
  };  // end of struct TestParameters

  //! \brief results of a uniaxial test
  struct UniaxialTestResults {
    /*!
     * \brief values of the first component of the gradients in the material
     * frame.
     */
    std::vector<mfem_mgis::real> g0;
    /*!
     * \brief values of the second component of the gradients in the material
     * frame.
     */
    std::vector<mfem_mgis::real> g1;
    /*!
     * \brief values of the first component of the thermodynamic forces in the
     * material frame.
     */
    std::vector<mfem_mgis::real> tf0;
    //! \brief values of the selected internal state variable, if any
    std::vector<mfem_mgis::real> v;
  };  // end of struct UniaxialTestResults

  /*!
   * \brief parse the command line options. Exits after printing the usage if
   * help is requested. Aborts if the mesh, the library or the behaviour is
   * missing.
   * \param[in, out] params: test parameters
   * \param[in] argc: number of arguments
   * \param[in] argv: arguments
   */
  [[maybe_unused]] static void parseCommandLineOptions(TestParameters& params,
                                                       int argc,
                                                       char** argv) {
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&params.mesh_file, "-m", "--mesh", "Mesh file to use.");
    args.AddOption(&params.reference_file, "-r", "--reference-file",
                   "Reference file.");
    args.AddOption(&params.lambda_reference_file, "-rl",
                   "--reference-lambda-file",
                   "Reference file for the Lagrange multipliers of the "
                   "multi-point constraints.");
    args.AddOption(&params.behaviour, "-b", "--behaviour",
                   "Name of the behaviour.");
    args.AddOption(&params.isv_name, "-v", "--internal-state-variable",
                   "Internal variable name to be post-processed.");
    args.AddOption(&params.library, "-l", "--library", "Material library.");
    args.AddOption(&params.linearsolver, "-ls", "--linearsolver",
                   "identifier of the linear solver. Serial: 0 -> CG, "
                   "1 -> GMRES, 2 -> UMFPack. Parallel: 0 -> CG, 1 -> GMRES, "
                   "2 -> HypreFGMRES, 3 -> MUMPS (HyprePCG without MUMPS), "
                   "4 -> HypreGMRES");
    args.AddOption(&params.nonlinear_solver, "-nls", "--nonlinear-solver",
                   "Name of the nonlinear solver.");
    args.AddOption(&params.constraint_strategy, "-cs", "--constraint-strategy",
                   "enforcement strategy of the multi-point constraints: "
                   "Elimination or LagrangeMultipliers");
    args.AddOption(&params.order, "-o", "--order",
                   "Finite element order (polynomial degree).");
    args.AddOption(&params.parallel, "-p", "--parallel",
                   "choose between serial (-p 0) and parallel (-p 1)");
    args.AddOption(&params.friction_method, "", "--friction-method",
                   "Coulomb friction resolution method: FrictionForce, "
                   "FixedMultiplier, Regularized, SemiSmoothNewton or "
                   "PrimalDualActiveSet.");
    args.AddOption(&params.friction_regularization, "",
                   "--friction-regularization",
                   "regularization parameter smoothing the Coulomb friction "
                   "cone.");
    args.AddOption(&params.friction_tangential_stiffness, "",
                   "--friction-tangential-stiffness",
                   "tangential stiffness of the elastic tangential interface "
                   "of the PrimalDualActiveSet method.");
    args.AddOption(&params.friction_acceleration, "",
                   "--friction-acceleration",
                   "fixed-point acceleration of the outer iteration of the "
                   "AugmentedLagrangian method: None, CrossSecant or "
                   "UAnderson.");
    args.AddOption(&params.friction_anderson_method_order, "",
                   "--friction-anderson-method-order",
                   "Anderson method order (number of stored iterates combined) "
                   "of the UAnderson acceleration.");
    args.AddOption(&params.friction_anderson_alternance, "",
                   "--friction-anderson-alternance",
                   "Anderson alternance order (mixing period) of the UAnderson "
                   "acceleration.");
    args.AddOption(&params.friction_uzawa_tolerance, "",
                   "--friction-uzawa-tolerance",
                   "relative tolerance on the motion of the lagged reaction of "
                   "the outer Uzawa iteration of the AugmentedLagrangian "
                   "method.");
    args.AddOption(&params.friction_acceleration_trigger, "",
                   "--friction-acceleration-trigger",
                   "acceleration trigger of the selected acceleration "
                   "algorithm.");
    args.AddOption(&params.friction_acceleration_period, "",
                   "--friction-acceleration-period",
                   "acceleration period of the selected acceleration "
                   "algorithm.");
    args.AddOption(&params.friction_acceleration_epsilon, "",
                   "--friction-acceleration-epsilon",
                   "acceleration degeneracy scale of the selected acceleration "
                   "algorithm.");
    args.AddOption(&params.nbsteps, "", "--nbsteps",
                   "number of time steps.");
    args.AddOption(&params.relative_tolerance, "", "--relative-tolerance",
                   "relative tolerance on the L2 norm of the residual, i.e. the "
                   "convergence criterion of the non linear solver.");
    args.AddOption(&params.profile, "", "--profile", "", "--no-profile",
                   "enable/disable the profiling of the solver sections.");
    args.Parse();
    if (args.Help()) {
      args.PrintUsage(mfem_mgis::getOutputStream());
      mfem_mgis::finalize();
      std::exit(EXIT_SUCCESS);
    }
    if ((!args.Good()) || (params.mesh_file == nullptr) ||
        (params.library == nullptr) || (params.behaviour == nullptr)) {
      args.PrintUsage(mfem_mgis::getOutputStream());
      mfem_mgis::abort(EXIT_FAILURE);
    }
    // args.PrintOptions(mfem_mgis::getOutputStream());
  }  // end of parseCommandLineOptions

  /*!
   * \brief return the enforcement strategy selected by the `constraint_strategy`
   * test parameter
   * \param[in] parameters: test parameters
   * \return the enforcement strategy
   */
  [[maybe_unused]] static mfem_mgis::Strategy constraintStrategy(
      const TestParameters& parameters) {
    return std::string_view{parameters.constraint_strategy} ==
                   "LagrangeMultipliers"
               ? mfem_mgis::Strategy::LagrangeMultipliers
               : mfem_mgis::Strategy::Elimination;
  }  // end of constraintStrategy

  /*!
   * \brief create the linear solver selected by the `linearsolver` test
   * parameter. In sequential, unsupported choices fall back to the conjugate
   * gradient.
   * \tparam parallel: boolean stating if the computation is parallel
   * \tparam TestParametersT: type of the test parameters
   * \param[in, out] ctx: execution context
   * \param[in] fespace: finite element space
   * \param[in] parameters: test parameters
   * \return the linear solver, invalid on failure
   */
  template <bool parallel, typename TestParametersT>
  static mfem_mgis::LinearSolverHandler getLinearSolver(
      mfem_mgis::Context& ctx,
      mfem_mgis::FiniteElementSpace<parallel>& fespace,
      const TestParametersT& parameters) {
    auto& f = LinearSolverFactory<parallel>::getFactory();
    // preconditionner hypreBoomerAMG
    const auto options = mfem_mgis::Parameters{{"VerbosityLevel", 0}};
    const auto ilu = mfem_mgis::Parameters{
        {"Name", "HypreILU"},
        {"Options", mfem_mgis::Parameters{{"HypreILULevelOfFill", 1}}}};
    const auto diagscale =
        mfem_mgis::Parameters{{"Name", "HypreDiagScale"}, {"Options", options}};
    const auto parasail =
        mfem_mgis::Parameters{{"Name", "HypreParaSails"}, {"Options", options}};

    bool is_default_test_case = parameters.linearsolver == 0;
#ifndef MFEM_USE_SUITESPARSE
    is_default_test_case |=
        (parameters.parallel == 0 && parameters.linearsolver == 2);
#endif
#ifndef MFEM_USE_MUMPS
    is_default_test_case |=
        (parameters.parallel == 0 && parameters.linearsolver == 3);
#endif
    is_default_test_case |=
        (parameters.parallel == 0 && parameters.linearsolver > 3);
    // default solver
    if (is_default_test_case) {
      return f.generate(ctx, "CGSolver", fespace,
                        {{"VerbosityLevel", 1},
                         {"AbsoluteTolerance", 1e-12},
                         {"RelativeTolerance", 1e-12},
                         {"MaximumNumberOfIterations", 5000}});
    } else if (parameters.linearsolver == 1) {
      return f.generate(ctx, "GMRESSolver", fespace,
                        {{"VerbosityLevel", 1},
                         {"AbsoluteTolerance", 1e-12},
                         {"RelativeTolerance", 1e-12},
                         {"MaximumNumberOfIterations", 100000}});
#ifdef MFEM_USE_SUITESPARSE
    } else if (!parallel && parameters.linearsolver == 2) {
      return f.generate(ctx, "UMFPackSolver", fespace, {});
#endif
#ifdef MFEM_USE_MUMPS
    } else if (parallel && parameters.linearsolver == 3) {
      // the friction tangent of the AugmentedLagrangian method is unsymmetric
      // in the slip regime (non associative friction), and the symmetric mode
      // of MUMPS would discard the upper triangular part of the operator: the
      // unsymmetric mode is used for all the test cases
      return f.generate(ctx, "MUMPSSolver", fespace, {{"Symmetric", false}});
#endif
    } else if (parallel && parameters.linearsolver == 2) {
      return f.generate(ctx, "HypreFGMRES", fespace,
                        {{"VerbosityLevel", 1},
                         {"Tolerance", 1e-12},
                         {"Preconditioner", ilu},
                         {"MaximumNumberOfIterations", 5000}});
    } else if (parallel && parameters.linearsolver == 3) {
      return f.generate(ctx, "HyprePCG", fespace,
                        {{"VerbosityLevel", 1},
                         {"Tolerance", 1e-12},
                         {"Preconditioner", diagscale},
                         {"MaximumNumberOfIterations", 5000}});
    } else if (parallel && parameters.linearsolver == 4) {
      return f.generate(ctx, "HypreGMRES", fespace,
                        {{"VerbosityLevel", 1},
                         {"Tolerance", 1e-12},
                         //{"Preconditioner", parasail},
                         {"MaximumNumberOfIterations", 5000}});
    } else if (parallel && parameters.linearsolver == 5) {
      return f.generate(ctx, "HypreGMRES", fespace,
                        {{"VerbosityLevel", 1},
                         {"Tolerance", 1e-12},
                         {"MaximumNumberOfIterations", 5000}});
    }
    return ctx.registerErrorMessage("unsupported linear solver");
  }  // end of getLinearSolver

  /*!
   * \brief set the linear solver of the problem. Aborts on failure.
   * \tparam TestParametersT: type of the test parameters
   * \param[in] a: attribute stating that this function may abort on error
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   */
  template <typename TestParametersT>
  [[maybe_unused]] static void setLinearSolver(
      [[maybe_unused]] attributes::MayAbort a,
      Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const TestParametersT& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto s = [&] {
      if (parameters.parallel == 1) {
#ifdef MFEM_USE_MPI
        auto& fespace = problem.getFiniteElementDiscretization()
                            .getFiniteElementSpace<true>();
        return getLinearSolver<true>(ctx, fespace, parameters);
#else
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      auto& fespace = problem.getFiniteElementDiscretization()
                          .getFiniteElementSpace<false>();
      return getLinearSolver<false>(ctx, fespace, parameters);
    }();
    problem.setLinearSolver(ctx, std::move(s)) | or_die;
  }  // end of setLinearSolver

  /*!
   * \brief append the values at the first integration point of the given
   * state to the results. Does nothing if the material has no integration
   * point.
   * \param[in, out] r: results
   * \param[in] m: material
   * \param[in] s: material state
   * \param[in] parameters: test parameters
   */
  [[maybe_unused]] static void extractResults(
      UniaxialTestResults& r,
      const mfem_mgis::Material& m,
      const mgis::behaviour::MaterialStateManager& s,
      const TestParameters& parameters) {
    if (m.n != 0) {
      r.g0.push_back(s.gradients[0]);
      r.g1.push_back(s.gradients[1]);
      r.tf0.push_back(s.thermodynamic_forces[0]);
      if (parameters.isv_name != nullptr) {
        const auto vo = mgis::behaviour::getVariableOffset(
            m.b.isvs, parameters.isv_name, m.b.hypothesis);
        r.v.push_back(s.internal_state_variables[vo]);
      } else {
        r.v.push_back(0);
      }
    }
  }  // end of extractResults

  /*!
   * \brief append the values at the beginning of the time step to the results
   * \param[in, out] r: results
   * \param[in] m: material
   * \param[in] parameters: test parameters
   */
  [[maybe_unused]] static void extractInitialResults(
      UniaxialTestResults& r,
      const mfem_mgis::Material& m,
      const TestParameters& parameters) {
    extractResults(r, m, m.s0, parameters);
  }  // end of extractInitialResults

  /*!
   * \brief append the values at the end of the time step to the results
   * \param[in, out] r: results
   * \param[in] m: material
   * \param[in] parameters: test parameters
   */
  [[maybe_unused]] static void extractResults(
      UniaxialTestResults& r,
      const mfem_mgis::Material& m,
      const TestParameters& parameters) {
    extractResults(r, m, m.s1, parameters);
  }  // end of extractResults

  /*!
   * \brief compare the results to the reference file, if any
   * \param[in] r: results
   * \param[in] m: material
   * \param[in] parameters: test parameters
   * \param[in] eeps: tolerance on the second component of the gradients and
   * on the internal state variable
   * \param[in] seps: tolerance on the thermodynamic forces
   * \return true if the results match the reference values on all processes
   */
  [[maybe_unused]] static bool checkResults(UniaxialTestResults& r,
                                            const mfem_mgis::Material& m,
                                            const TestParameters& parameters,
                                            const real eeps,
                                            const real seps) {
    // comparison to reference results
    bool success = true;
    if ((m.n != 0) && (parameters.reference_file != nullptr) &&
        (parameters.reference_file[0] != '\0')) {
      std::ifstream in(parameters.reference_file);
      if (in) {
        auto check = [&success](const auto cv,  // computed value
                                const auto rv,  // reference value,
                                const auto ev, const auto msg) {
          const auto e = std::abs(cv - rv);
          if (e > ev) {
            mfem_mgis::getErrorStream()
                << "test failed (" << msg << ", " << cv << " vs " << rv
                << ", error " << e << ")\n";
            success = false;
          }
        };
        for (std::vector<mfem_mgis::real>::size_type i = 0; i != r.g0.size();
             ++i) {
          auto g0_ref = mfem_mgis::real{};
          auto g1_ref = mfem_mgis::real{};
          auto tf0_ref = mfem_mgis::real{};
          auto v_ref = mfem_mgis::real{};
          in >> g0_ref >> g1_ref >> tf0_ref >> v_ref;
          check(r.g1[i], g1_ref, eeps, "invalid transverse gradients");
          check(r.tf0[i], tf0_ref, seps, "invalid thermodynamic force value");
          check(r.v[i], v_ref, eeps, "invalid internal state variable");
        }
      } else {
        mfem_mgis::getErrorStream()
            << "test failed (unable to open the reference file '"
            << parameters.reference_file << "')\n";
        success = false;
      }
    }  // end of if (m1.n != 0)
#ifdef MFEM_USE_MPI
    const auto& fed =
        m.getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      MPI_Allreduce(MPI_IN_PLACE, &success, 1, MPI_CXX_BOOL, MPI_LAND,
                    getMPICommunicator(fed));
    }
#endif /* MFEM_USE_MPI */
    return success;
  }  // end of checkResults

  /*!
   * \brief save the results in a file
   * \param[in] f: file name
   * \param[in] r: results
   */
  [[maybe_unused]] static void saveResults(const std::string& f,
                                           const UniaxialTestResults& r) {
    std::ofstream out(f);
    out.precision(14);
    for (std::vector<mfem_mgis::real>::size_type i = 0; i != r.g0.size(); ++i) {
      out << r.g0[i] << " " << r.g1[i] << " " << r.tf0[i] << " " << r.v[i]
          << '\n';
    }
  }

  /*!
   * \brief solve the problem with a constant time step and extract the results
   * of material 1. Aborts on failure.
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \param[in] t0: initial time
   * \param[in] t1: final time
   * \param[in] nsteps: number of time steps
   * \return the results
   */
  [[maybe_unused]] static UniaxialTestResults solve(
      Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const TestParameters& parameters,
      const mfem_mgis::real t0,
      const mfem_mgis::real t1,
      const mfem_mgis::size_type nsteps) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    const auto dt = (t1 - t0) / nsteps;
    auto r = mfem_mgis::unit_tests::UniaxialTestResults{};
    extractInitialResults(r, m1, parameters);
    // loop over time step
    auto t = t0;
    for (mfem_mgis::size_type i = 0; i != nsteps; ++i) {
      // resolution

      // timers are not used here
      const auto step_name = "step" + std::to_string(i);
      mfem_mgis::getOutputStream() << step_name << std::endl;
      // CatchTimeSection(step_name);
      {
        // CatchNestedTimeSection("solve");
        problem.solve(ctx, t, dt) | or_die;
      }
      {
        // CatchNestedTimeSection("post_processing_timer");
        problem.executePostProcessings(ctx, t, dt) | or_die;
      }
      {
        // CatchNestedTimeSection("update");
        problem.update(ctx) | or_die;
      }
      t += dt;
      extractResults(r, m1, parameters);
    }
    return r;
  }

}  // end of namespace mfem_mgis::unit_tests

#endif /* LIB_MFEM_MGIS_UNITTESTINGUTILITIES_HXX */
