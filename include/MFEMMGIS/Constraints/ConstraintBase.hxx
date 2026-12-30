/*!
 * \file   include/MFEMMGIS/Constraints/ConstraintBase.hxx
 * \brief  This file declares the `ConstraintBase` class
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX

#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class for multi-point constraints
   *
   * This class provides the default implementations of the optional features
   * declared by `AbstractConstraint`: the constraint values are fixed, i.e.
   * `updateConstraintValue` does nothing, the constraint has no coarse
   * coupling, i.e. `getCoarseRow` returns an empty optional reference, the
   * constraint is not unilateral, i.e. `isUnilateral` returns false,
   * `getCandidateConstraintMatrix` returns an empty optional reference,
   * `updateActiveSet` and `releaseTensileRows` return false,
   * `accumulateCurvatureHessian` and `refreshConstraintRows` do nothing, and
   * the enforcement strategy is `Strategy::Elimination` with its default
   * method, which can be changed with `setStrategy` or
   * `setStrategySpecifications`. Constraints whose value depends on the time
   * shall override `updateConstraintValue`.
   *
   * The constraint matrix, its row starts and its right-hand side remain pure
   * virtual: a concrete constraint shall provide them.
   *
   * \see AbstractConstraint
   */
  struct MFEM_MGIS_EXPORT ConstraintBase : AbstractConstraint {
    /*!
     * \brief update the value of the constraints
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success
     * \note the default implementation does nothing, which means that the
     * constraint values are fixed. Constraints whose value depends on the
     * time shall override this method.
     */
    [[nodiscard]] bool updateConstraintValue(Context& ctx,
                                             const real t) noexcept override;
    /*!
     * \brief get the local row defining the coarse coupling of the constraint
     * \return an empty optional reference, the constraint having no coarse
     * coupling
     */
    [[nodiscard]] OptionalReference<const mfem::SparseMatrix> getCoarseRow()
        const noexcept override;
    /*!
     * \brief get the global rows of the constraint, see issue #572
     * \return an empty optional reference, the constraint having no global row
     */
    [[nodiscard]] OptionalReference<const mfem::SparseMatrix> getGlobalRows()
        const noexcept override;
    /*!
     * \brief get the right-hand side of the global rows
     * \return an empty vector, the constraint having no global row
     */
    [[nodiscard]] const mfem::Vector& getGlobalRowsRHS()
        const noexcept override;
    /*!
     * \brief returns true if the constraint is unilateral, i.e. if it reads
     * `C u <= d`
     * \return false, the constraint reading `C u = d`
     */
    [[nodiscard]] bool isUnilateral() const noexcept override;
    /*!
     * \brief get the candidate rows of a unilateral constraint
     * \return an empty optional reference, the constraint not being unilateral
     */
    [[nodiscard]] OptionalReference<const mfem::SparseMatrix>
    getCandidateConstraintMatrix() const noexcept override;
    /*!
     * \brief update the active set of a unilateral constraint
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \return false, the constraint not being unilateral and the exposed
     * constraint data being left unchanged
     */
    [[nodiscard]] std::optional<bool> updateActiveSet(
        Context& ctx, const mfem::Vector& u) noexcept override;
    /*!
     * \brief refresh the rows of the constraint at the current estimate of
     * the unknowns, without changing the active set
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \return true, the rows of the constraint not depending on the unknowns
     * \note the rows being fixed, there is nothing to refresh, see
     * `AbstractConstraint::refreshConstraintRows`
     */
    bool refreshConstraintRows(Context& ctx,
                               const mfem::Vector& u) noexcept override;
    /*!
     * \brief release the active rows of a unilateral constraint which are in
     * traction
     * \param[in, out] ctx: execution context
     * \param[in] row_multipliers: Lagrange multipliers of the exposed rows
     * \param[in] tolerance: tolerance on the traction forces
     * \return false, the exposed constraint data being left unchanged
     */
    [[nodiscard]] std::optional<bool> releaseTensileRows(
        Context& ctx,
        const mfem::Vector& row_multipliers,
        const real tolerance) noexcept override;
    /*!
     * \brief accumulate the curvature term of the consistent linearization of
     * the rows of the constraint into a matrix
     * \param[in, out] hessian: left unchanged, the constraint not providing
     * the curvature of its rows
     * \param[in] row_multipliers: Lagrange multipliers of the rows of
     * `getConstraintMatrix`
     * \param[in] u: current estimate of the unknowns
     * \note the linearization is then incomplete (quasi-Newton), see
     * `AbstractConstraint::accumulateCurvatureHessian`
     */
    void accumulateCurvatureHessian(mfem::SparseMatrix& hessian,
                                    const mfem::Vector& row_multipliers,
                                    const mfem::Vector& u)
        const noexcept override;
    /*!
     * \brief revert the internal state of the constraint to the beginning of
     * the time step
     * \note the default implementation does nothing, the exposed data of a
     * bilateral constraint not depending on the solution. Unilateral
     * constraints override it to restore the active set and discard the row
     * gaps
     */
    void revert() override;
    /*!
     * \brief save the internal state of the constraint at the end of a time
     * step which is accepted
     * \note the default implementation does nothing
     */
    void update() override;
    /*!
     * \brief get the strategy used to enforce the constraint
     * \return the strategy
     */
    [[nodiscard]] Strategy getStrategy() const noexcept override;
    /*!
     * \brief get the method used to enforce the constraint within the
     * strategy
     * \return the name of the method
     * \see StrategySpecifications
     */
    [[nodiscard]] const std::string& getStrategyMethod()
        const noexcept override;
    /*!
     * \brief get the method parameters of the strategy
     * \return the method parameters
     * \see StrategySpecifications
     */
    [[nodiscard]] const Parameters& getStrategyMethodParameters()
        const noexcept override;
    /*!
     * \brief set the strategy used to enforce the constraint
     * \param[in] s: strategy
     * \note the method is reset to the default method of the strategy; use
     * `setStrategySpecifications` to set the method and its parameters
     */
    void setStrategy(const Strategy s) noexcept override;
    /*!
     * \brief set the enforcement strategy and method of the constraint
     * \param[in] spec: strategy specification
     * \see StrategySpecifications
     */
    void setStrategySpecifications(
        const StrategySpecifications& spec) noexcept override;
    /*!
     * \brief get the revision of the exposed constraint data
     * \return the revision counter of the exposed data
     * \see AbstractConstraint::getConstraintDataRevision
     */
    [[nodiscard]] std::size_t getConstraintDataRevision()
        const noexcept override {
      return this->constraint_data_revision;
    }
    //! \brief destructor
    ~ConstraintBase() override;

   protected:
    //! \brief mark the exposed constraint data as changed: the revision
    //! counter is incremented, so that the enforcement sync of the next
    //! residual is not skipped, see
    //! AbstractConstraint::getConstraintDataRevision
    void markConstraintDataChanged() noexcept {
      ++this->constraint_data_revision;
    }
    //! \brief revision of the exposed constraint data: the constraint matrix,
    //! its row starts and its right-hand side, together with the global rows
    //! and their right-hand side. It is null as long as
    //! `markConstraintDataChanged` has not been called: the modifications of
    //! the data are then considered as not reported
    std::size_t constraint_data_revision = 0;
    //! \brief strategy used to enforce the constraint
    Strategy strategy = Strategy::Elimination;
    //! \brief method used within the strategy
    std::string strategy_method = defaultMethodOf(Strategy::Elimination);
    //! \brief method parameters of the strategy
    Parameters strategy_method_parameters;
  };  // end of struct ConstraintBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX */
