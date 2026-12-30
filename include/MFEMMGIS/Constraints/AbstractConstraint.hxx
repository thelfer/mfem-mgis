/*!
 * \file   include/MFEMMGIS/Constraints/AbstractConstraint.hxx
 * \brief  This file declares the `AbstractConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX

#include <optional>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include <string>
#include <utility>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;

  /*!
   * \brief strategy used to enforce a multi-point constraint
   * \see AbstractConstraint::getStrategy and `ConstrainedNewtonSolver`
   */
  enum class Strategy {
    //! \brief the constraint is enforced by elimination
    Elimination,
    //! \brief the constraint is enforced by Lagrange multipliers
    LagrangeMultipliers
  };

  //! \brief name of the default method of the elimination strategy
  constexpr const auto elimination_default_method = "LiftingMap";
  //! \brief name of the method of the Lagrange multipliers strategy
  constexpr const auto lagrange_multipliers_method = "KarushKuhnTucker";
  //! \brief name of the Schur complement method of the elimination strategy
  constexpr const auto elimination_schur_complement_method = "SchurComplement";

  /*!
   * \brief enforcement strategy and method of a multi-point constraint
   *
   * The strategy is the algebra used to enforce the constraint, see
   * Strategy; the method is the linear algebra route used within the
   * strategy. The method is selected by the `Method` parameter of the
   * method dictionary, see `extractStrategySpecifications`; the default method
   * of a strategy is used when the `Strategy` parameter is a plain string or
   * when the method dictionary does not contain the `Method` parameter.
   * \see extractStrategySpecifications
   */
  struct MFEM_MGIS_EXPORT StrategySpecifications {
    //! \brief strategy used to enforce the constraint
    Strategy strategy;
    //! \brief method used within the strategy
    std::string method;
    //! \brief method parameters, including the `Method` parameter when present
    Parameters method_parameters;
  };

  /*!
   * \brief name of the default method of the given strategy
   * \param[in] s: strategy
   * \return the name of the default method
   */
  MFEM_MGIS_EXPORT const std::string& defaultMethodOf(
      const Strategy s) noexcept;

  /*!
   * \brief abstract base class for multi-point constraints
   *
   * A multi-point constraint reads `C u = d`, where `C` is a sparse matrix
   * whose columns are numbered in the true degrees of freedom of the finite
   * element space of the problem to which the constraint is added and `d` is
   * a known right-hand side.
   *
   * The rows of `C` can be grouped into blocks described by `row_starts`:
   * the rows whose indices belong to the interval
   * `[row_starts[k],row_starts[k+1])` define a block that can be treated
   * independently of the other blocks. Such a block structure is required by
   * elimination-based solvers, see `ConstrainedNewtonSolver`.
   *
   * This class is a pure interface: it defines the contract a constraint
   * shall fulfil, without providing any implementation. Default
   * implementations of the optional features are provided by `ConstraintBase`.
   *
   * \see ConstraintBase, ImposedNormalDisplacementConstraint
   */
  struct MFEM_MGIS_EXPORT AbstractConstraint {
    /*!
     * \brief get the constraint matrix
     * \return the constraint matrix `C` such that `C u = d`, where `u` are
     * the true degrees of freedom of the finite element space of the problem
     * to which the constraint is added
     */
    [[nodiscard]] virtual const mfem::SparseMatrix& getConstraintMatrix()
        const noexcept = 0;
    /*!
     * \brief get the row starts of the constraint matrix
     * \return an array of indices `row_starts` such that the rows whose
     * indices belong to the interval `[row_starts[k],row_starts[k+1])`
     * define a block of rows that can be treated independently of the other
     * blocks. The size of the array is thus `nblocks+1`, where `nblocks` is
     * the number of blocks. The first entry is zero and the last entry is
     * the number of rows of the constraint matrix.
     */
    [[nodiscard]] virtual const mfem::Array<int>& getRowStarts()
        const noexcept = 0;
    /*!
     * \brief get the right-hand side of the constraints
     * \return the vector `d` such that `C u = d`
     * \note the size of `d` is the number of rows of the constraint matrix
     */
    [[nodiscard]] virtual const mfem::Vector& getConstraintRHS()
        const noexcept = 0;
    /*!
     * \brief update the value of the constraints
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success
     * \note this method is called at the beginning of each time step, with
     * the time at the end of the time step, before the non linear solver is
     * called. The default implementation provided by `ConstraintBase` does
     * nothing, which means that the constraint values are fixed. Constraints
     * whose value depends on the time shall override this method.
     */
    [[nodiscard]] virtual bool updateConstraintValue(Context& ctx,
                                                     const real t) noexcept = 0;
    /*!
     * \brief get the local row defining the coarse coupling of the constraint
     * \return the local row `b` defining the scalar quantity `b u` that must
     * take the same value on all the MPI processes, or an empty optional
     * reference if the constraint has no coarse coupling. The row is empty if
     * the process has no constrained degree of freedom.
     * \note some constraints tie degrees of freedom that span several MPI
     * processes, so that their block structure is not processor-local. The
     * elimination-based solvers use this row to tie together the values taken
     * by the quantity `b u` on the different processes. See
     * `UniformNormalDisplacementConstraint`. The default implementation
     * provided by `ConstraintBase` returns an empty optional reference.
     * \warning in parallel computations, this method must return a non-empty
     * optional reference on all the processes or on none of them: the
     * enforcement runs collective operations conditionally on its presence,
     * and a process dependent presence would desynchronise them, see the A18
     * audit finding
     */
    [[nodiscard]] virtual OptionalReference<const mfem::SparseMatrix>
    getCoarseRow() const noexcept = 0;
    /*!
     * \brief get the global rows of the constraint, see issue #572
     * \return the matrix holding the rows whose columns are numbered in the
     * global true degrees of freedom of the finite element space, or an empty
     * optional reference if the constraint has no such row. Each row must be
     * emitted on exactly one process, the process owning it: a process shall
     * return here the rows it owns and an empty optional reference otherwise
     * \note a global row may act on degrees of freedom owned by other
     * processes. When the constraint is enforced by Lagrange multipliers in
     * parallel computations, such a row is assembled as the off-diagonal
     * entries of the coupled KKT system, its right-hand side being provided
     * by `getGlobalRowsRHS`. This is the generalisation of the coarse
     * coupling mechanism, which is restricted to a single scalar quantity
     * tied across the processes; see `getCoarseRow`. The default
     * implementation provided by `ConstraintBase` returns an empty optional
     * reference.
     */
    [[nodiscard]] virtual OptionalReference<const mfem::SparseMatrix>
    getGlobalRows() const noexcept = 0;
    /*!
     * \brief get the right-hand side of the global rows
     * \return the vector `d_g` such that `C_g u = d_g`, where `C_g` is the
     * matrix returned by `getGlobalRows`. Its size is the number of rows of
     * `getGlobalRows`, zero when there are none
     * \note the default implementation provided by `ConstraintBase` returns
     * an empty vector.
     * \see getGlobalRows
     */
    [[nodiscard]] virtual const mfem::Vector& getGlobalRowsRHS()
        const noexcept = 0;
    /*!
     * \brief returns true if the constraint is unilateral, i.e. if it reads
     * `C u <= d`
     * \return true if the constraint is an inequality, false if it reads
     * `C u = d`
     * \note unilateral constraints are handled by an active-set method in
     * `ConstrainedNewtonSolver`, which exposes to the solver only the rows of
     * the active set, treated as equalities. See `FractureSurfaceConstraint`.
     * The default implementation provided by `ConstraintBase` returns false.
     */
    [[nodiscard]] virtual bool isUnilateral() const noexcept = 0;
    /*!
     * \brief get the candidate rows of a unilateral constraint
     * \return the matrix holding all the candidate rows, i.e. the rows that
     * may become active, or an empty optional reference if the constraint is
     * not unilateral
     * \note the rows exposed by a unilateral constraint are a subset of its
     * candidate rows. The candidate rows must be used to check the guards that
     * apply to the whole set of rows that the constraint may expose, such as
     * the disjointness of the degrees of freedom involved in the constraints.
     * See `NonLinearEvolutionProblemImplementationBase::addBoundaryCondition`.
     * The default implementation provided by `ConstraintBase` returns an empty
     * optional reference.
     */
    [[nodiscard]] virtual OptionalReference<const mfem::SparseMatrix>
    getCandidateConstraintMatrix() const noexcept = 0;
    /*!
     * \brief update the active set of a unilateral constraint
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \return true if the exposed constraint data (matrix, row starts and
     * right-hand side) changed, false otherwise, and an empty optional on
     * failure
     * \note this method is called by `ConstrainedNewtonSolver` after each
     * non linear solve, with the current estimate of the solution. For a
     * unilateral constraint, it determines the active set from the solution
     * and rebuilds the exposed constraint data accordingly. The default
     * implementation provided by `ConstraintBase` does nothing and returns
     * false; only unilateral constraints override it.
     */
    [[nodiscard]] virtual std::optional<bool> updateActiveSet(
        Context& ctx, const mfem::Vector& u) noexcept = 0;
    /*!
     * \brief refresh the rows of the constraint at the current estimate of
     * the unknowns, without changing the active set
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     * \note for a unilateral constraint whose rows depend on the unknowns,
     * e.g. a contact normal evaluated at the deformed position of the nodes:
     * the rows and the right-hand side are re-evaluated at `u`, so that the
     * residual driven to zero by the Newton iteration is the residual of the
     * continuous constraint and the consistent tangent assembled by the
     * enforcement, see `accumulateCurvatureHessian`, is its exact tangent.
     * The active set is left untouched: it is decided by `updateActiveSet`
     * at the active-set iterations. This method is called at each Newton
     * iteration by `ConstrainedNewtonSolver`, for the constraints enforced by
     * Lagrange multipliers. The default implementation provided by
     * `ConstraintBase` does nothing, which suits the constraints whose rows
     * do not depend on the unknowns
     * \see updateActiveSet, accumulateCurvatureHessian
     */
    [[nodiscard]] virtual bool refreshConstraintRows(Context& ctx,
                                                     const mfem::Vector& u)
        noexcept = 0;
    /*!
     * \brief get the revision of the exposed constraint data
     * \return the revision counter of the exposed data: the constraint
     * matrix, its row starts and its right-hand side, together with the
     * global rows and their right-hand side
     *
     * The counter is incremented each time the exposed data is modified:
     * by the geometry refresh of `refreshConstraintRows`, by the time
     * dependence of `updateConstraintValue`, by the active-set updates of
     * `updateActiveSet` and `releaseTensileRows`. `ConstrainedNewtonSolver`
     * compares it against the revision captured at the last enforcement
     * sync and skips the sync when no constraint enforced by Lagrange
     * multipliers has changed its exposed data, see the dirty flag of
     * issue #582
     *
     * \note the default implementation returns zero, which means that the
     * constraint does not report the modifications of its data: the
     * enforcement is then synced at each evaluation of the residual. A
     * constraint which returns another value shall change it at each
     * modification, see `ConstraintBase::markConstraintDataChanged`
     * \see ConstraintBase::markConstraintDataChanged
     */
    [[nodiscard]] virtual std::size_t getConstraintDataRevision()
        const noexcept {
      return 0;
    }
    /*!
     * \brief release the active rows of a unilateral constraint which are in
     * traction
     * \param[in, out] ctx: execution context
     * \param[in] row_multipliers: Lagrange multipliers of the exposed rows
     * \param[in] tolerance: a row is released if its traction force is
     * tensile, i.e. if the signed quantity built from its Lagrange multiplier
     * and its row scale is smaller than the opposite of this value
     * \return true if the exposed constraint data (matrix, row starts and
     * right-hand side) changed, false otherwise, and an empty optional on
     * failure
     * \note this method is called by `ConstrainedNewtonSolver` after each
     * non linear solve, before `updateActiveSet`. The default implementation
     * provided by `ConstraintBase` does nothing and returns false.
     */
    [[nodiscard]] virtual std::optional<bool> releaseTensileRows(
        Context& ctx,
        const mfem::Vector& row_multipliers,
        const real tolerance) noexcept = 0;
    /*!
     * \brief accumulate the curvature term of the consistent linearization of
     * the rows of the constraint into a matrix
     * \param[in, out] hessian: the matrix is accumulated as
     * `hessian += sum_i lambda_i grad^2 c_i`, where `c_i(u)` is the residual
     * of the `i`-th row of `getConstraintMatrix` as a function of the
     * unknowns `u`, `lambda_i` the Lagrange multiplier of the row and
     * `grad^2 c_i` its Hessian with respect to `u`
     * \param[in] row_multipliers: Lagrange multipliers of the rows of
     * `getConstraintMatrix`, in the order of the rows, in physical units, as
     * returned by `ConstrainedNewtonSolver::getLagrangeMultipliers`
     * \param[in] u: current estimate of the unknowns
     * \note this term makes the Newton iteration on the coupled KKT system
     * consistent with the dependence of the constraint rows on the unknowns:
     * it is the Hessian of the Lagrangian of the constraint part. The term is
     * optional: the default implementation provided by `ConstraintBase` does
     * nothing, so that the linearization is then incomplete (quasi-Newton)
     * and the enforcement falls back on the rows of the constraint matrix,
     * which are refreshed at each active-set iteration by unilateral
     * constraints, see `updateActiveSet`. The implementation shall not
     * perform collective operations: it is called by all the processes, which
     * may not own the same rows
     * \see ConstraintEnforcement::assembleCoupledSystem
     */
    virtual void accumulateCurvatureHessian(mfem::SparseMatrix& hessian,
                                            const mfem::Vector& row_multipliers,
                                            const mfem::Vector& u)
        const noexcept = 0;
    /*!
     * \brief revert the internal state of the constraint to the beginning of
     * the time step
     * \note this method is called by
     * `NonLinearEvolutionProblemImplementationBase::revert` when a time step
     * is discarded, e.g. by substepping. The default implementation provided
     * by `ConstraintBase` does nothing, which suits the constraints whose
     * exposed data do not depend on the solution. Unilateral constraints
     * override it to restore the active set saved by the last call to
     * `update`, so that the retry starts from the state of the beginning of
     * the time step, and to discard the row gaps and the cached time, which
     * are recomputed during the next resolution. The frictional unilateral
     * constraints restore the friction state saved by the last call to
     * `update` as well, so that the retry does not warm-start the friction
     * from the unconverged iterate of the discarded resolution. The active
     * set computed during the discarded resolution must not survive into the
     * retry.
     * \note this method is not marked `noexcept`: the unilateral overrides
     * rebuild the exposed data, which allocates, and an allocation failure
     * shall be reported by the `catch (...)` handler of the caller instead of
     * terminating the process, see the A34 audit finding
     */
    virtual void revert() = 0;
    /*!
     * \brief save the internal state of the constraint at the end of a time
     * step which is accepted
     * \note this method is called by
     * `NonLinearEvolutionProblemImplementationBase::update`. The default
     * implementation provided by `ConstraintBase` does nothing. Unilateral
     * constraints override it to save their active set, see `revert`
     */
    virtual void update() = 0;
    /*!
     * \brief get the strategy used to enforce the constraint
     * \return the strategy
     * \note the default strategy is `Strategy::Elimination`, see
     * `ConstraintBase`. The strategy is read from the `Strategy` parameter of
     * the parameters constructor of the constraints, see `ConstraintFactory`,
     * and can be changed with the `setStrategy` method. The unique constrained
     * Newton solver of the library enforces the constraints whose strategy is
     * `Strategy::Elimination` by elimination and the constraints whose
     * strategy is `Strategy::LagrangeMultipliers` by Lagrange multipliers.
     */
    [[nodiscard]] virtual Strategy getStrategy() const noexcept = 0;
    /*!
     * \brief get the method used to enforce the constraint within the
     * strategy
     * \return the name of the method, the default method of the strategy
     * when the `Strategy` parameter is a plain string or when the method
     * dictionary does not contain the `Method` parameter
     * \see StrategySpecifications
     */
    [[nodiscard]] virtual const std::string& getStrategyMethod()
        const noexcept = 0;
    /*!
     * \brief get the method parameters of the strategy
     * \return the method parameters, empty when the `Strategy` parameter is
     * a plain string
     * \see StrategySpecifications
     */
    [[nodiscard]] virtual const Parameters& getStrategyMethodParameters()
        const noexcept = 0;
    /*!
     * \brief set the strategy used to enforce the constraint
     * \param[in] s: strategy
     * \note the method is reset to the default method of the strategy; use
     * `setStrategySpecifications` to set the method and its parameters
     */
    virtual void setStrategy(const Strategy s) noexcept = 0;
    /*!
     * \brief set the enforcement strategy and method of the constraint
     * \param[in] spec: strategy specification
     * \see StrategySpecifications
     */
    virtual void setStrategySpecifications(
        const StrategySpecifications& spec) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractConstraint() noexcept;
  };  // end of struct AbstractConstraint

  /*!
   * \brief extract the enforcement strategy from the parameters of a
   * constraint
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw an exception
   * \param[in] params: parameters of the constraint
   * \return the strategy, `Strategy::Elimination` if the `Strategy`
   * parameter is absent
   * \throws std::runtime_error if the `Strategy` parameter is present but
   * does not read `Elimination` or `LagrangeMultipliers`
   */
  MFEM_MGIS_EXPORT Strategy extractStrategy(attributes::Throwing throwing,
                                            const Parameters& params);
  /*!
   * \brief extract the enforcement strategy from the parameters of a
   * constraint
   * \param[in, out] ctx: execution context
   * \param[in] params: parameters of the constraint
   * \param[out] s: the extracted strategy
   * \return true on success, `Strategy::Elimination` being used when the
   * `Strategy` parameter is absent
   */
  MFEM_MGIS_EXPORT bool extractStrategy(Context& ctx,
                                        const Parameters& params,
                                        Strategy& s) noexcept;
  /*!
   * \brief extract the enforcement strategy and method of a constraint from
   * the parameters of a constraint
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw an exception
   * \param[in] params: parameters of the constraint
   * \return the strategy specification, the default strategy and default
   * method being used when the `Strategy` parameter is absent
   * \throws std::runtime_error if the `Strategy` parameter is present but
   * cannot be interpreted: the parameter is neither a string nor a
   * dictionary with a single entry whose value is a dictionary of the
   * method parameters; the strategy name is unknown; the method dictionary
   * of the elimination strategy contains an unknown key, an unknown method
   * or an invalid value (`Tolerance` must be a real greater than zero); the
   * method dictionary of the
   * Lagrange multipliers strategy contains the `Method` key or an unknown
   * key; a common parameter has an invalid value (`MaximumActiveSetIterations`
   * must be an integer greater than or equal to one, `LinearSolver` must be
   * a non-empty string or a dictionary whose single key is the name of the
   * linear solver and whose value is a dictionary of options,
   * `MultiplierResidualTolerance` must be a real greater than or equal to
   * zero)
   * \note the method dictionaries are:
   * - elimination strategies: `Method` (LiftingMap, the default, or
   *   SchurComplement), `Tolerance`;
   * - Lagrange multipliers strategy (KarushKuhnTucker, the single method):
   *   no `Method` key;
   * - all methods: `MaximumActiveSetIterations`, `LinearSolver`
   * \note the `Strategy` parameter reads either a string, the name of the
   * strategy, or a dictionary whose single key is the name of the strategy
   * and whose value is a dictionary of the method parameters of the
   * strategy, for instance
   * `{"Strategy", dict{{"Elimination", dict{{"Method",
   * "SchurComplement"}}}}}`
   * \see StrategySpecifications
   */
  MFEM_MGIS_EXPORT StrategySpecifications extractStrategySpecifications(
      attributes::Throwing throwing, const Parameters& params);
  /*!
   * \brief extract the enforcement strategy and method of a constraint from
   * the parameters of a constraint
   * \param[in, out] ctx: execution context
   * \param[in] params: parameters of the constraint
   * \param[out] spec: the extracted strategy specification
   * \return true on success, the default strategy and default method being
   * used when the `Strategy` parameter is absent
   * \see StrategySpecifications
   */
  MFEM_MGIS_EXPORT bool extractStrategySpecifications(
      Context& ctx,
      const Parameters& params,
      StrategySpecifications& spec) noexcept;
  /*!
   * \brief get the relative tolerance used by the elimination strategy to
   * decide whether a pivot vanishes when the slaved degrees of freedom are
   * selected, i.e. whether the rows of a block are dependent
   * \param[in] ctx: execution context
   * \param[in] c: constraint
   * \return the tolerance, 1e-10 when the Tolerance method parameter is
   * absent
   */
  MFEM_MGIS_EXPORT real
  getMethodTolerance(Context& ctx, const AbstractConstraint& c) noexcept;
  /*!
   * \brief get the maximum number of active-set iterations of the unilateral
   * constraints
   * \param[in] ctx: execution context
   * \param[in] c: constraint
   * \return 100 by default, the value of the MaximumActiveSetIterations method
   * parameter otherwise
   * \note the common method parameters, i.e. MaximumActiveSetIterations and
   * LinearSolver, are read from the first constraint of the problem, and
   * MultiplierResidualTolerance from the first constraint enforced by
   * Lagrange multipliers
   */
  MFEM_MGIS_EXPORT size_type getMethodMaximumActiveSetIterations(
      Context& ctx, const AbstractConstraint& c) noexcept;
  /*!
   * \brief get the name and the options of the linear solver used for the
   * constrained resolution, overriding the linear solver of the problem
   * \param[in] ctx: execution context
   * \param[in] c: constraint
   * \return an empty name when the LinearSolver method parameter is absent
   */
  MFEM_MGIS_EXPORT std::pair<std::string, Parameters> getMethodLinearSolver(
      Context& ctx, const AbstractConstraint& c) noexcept;
  /*!
   * \brief get the absolute tolerance of the residual check of the
   * constraints enforced by Lagrange multipliers
   * \param[in] ctx: execution context
   * \param[in] c: constraint
   * \return -1 when the MultiplierResidualTolerance method parameter is
   * absent, which means that the tolerances of the non linear solver are
   * used
   */
  MFEM_MGIS_EXPORT real getMethodMultiplierResidualTolerance(
      Context& ctx, const AbstractConstraint& c) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX */
