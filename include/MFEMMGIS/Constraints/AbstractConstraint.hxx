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
#include "MFEMMGIS/Config.hxx"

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
     * take the same value on all the MPI processes, or `nullptr` if the
     * constraint has no coarse coupling. The row is empty if the process has no
     * constrained degree of freedom.
     * \note some constraints tie degrees of freedom that span several MPI
     * processes, so that their block structure is not processor-local. The
     * elimination-based solvers use this row to tie together the values taken
     * by the quantity `b u` on the different processes. See
     * `UniformNormalDisplacementConstraint`. The default implementation
     * provided by `ConstraintBase` returns `nullptr`.
     */
    [[nodiscard]] virtual const mfem::SparseMatrix* getCoarseRow()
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
     * may become active, or `nullptr` if the constraint is not unilateral
     * \note the rows exposed by a unilateral constraint are a subset of its
     * candidate rows. The candidate rows must be used to check the guards that
     * apply to the whole set of rows that the constraint may expose, such as
     * the disjointness of the degrees of freedom involved in the constraints.
     * See `NonLinearEvolutionProblemImplementationBase::addBoundaryCondition`.
     * The default implementation provided by `ConstraintBase` returns
     * `nullptr`.
     */
    [[nodiscard]] virtual const mfem::SparseMatrix*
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
     * \brief release the active rows of a unilateral constraint which are in
     * traction
     * \param[in, out] ctx: execution context
     * \param[in] row_multipliers: Lagrange multipliers of the exposed rows
     * \param[in] tolerance: a row is released if the norm of its traction
     * force is greater than this value
     * \return true if the exposed constraint data (matrix, row starts and
     * right-hand side) changed, false otherwise
     * \note this method is called by `ConstrainedNewtonSolver` after each
     * non linear solve, before `updateActiveSet`. The default implementation
     * provided by `ConstraintBase` does nothing and returns false.
     */
    [[nodiscard]] virtual bool releaseTensileRows(
        Context& ctx,
        const mfem::Vector& row_multipliers,
        const real tolerance) noexcept = 0;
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
     * \brief set the strategy used to enforce the constraint
     * \param[in] s: strategy
     */
    virtual void setStrategy(const Strategy s) noexcept = 0;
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

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX */
