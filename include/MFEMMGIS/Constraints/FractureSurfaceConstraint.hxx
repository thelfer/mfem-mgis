/*!
 * \file   include/MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx
 * \brief  This file declares the `FractureSurfaceConstraint` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_FRACTURESURFACECONSTRAINT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_FRACTURESURFACECONSTRAINT_HXX

#include <functional>
#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;
  struct Parameters;
  struct ConstraintFactory;

  /*!
   * \brief a unilateral multi-point constraint forbidding the interpenetration
   * of a fracture surface
   *
   * This constraint is the unilateral counterpart of
   * `ImposedNormalDisplacementConstraint`: whereas the latter prescribes the
   * normal displacement (`n . u = g`), this constraint imposes the inequality
   *
   * ```
   * n_i . u_i <= gap(x_i, y_i, [z_i,] t)
   * ```
   *
   * for each constrained node `i`, where `n_i` is the outward normal,
   * `(x_i, y_i, [z_i,])` are the coordinates of the node and `t` the time. The
   * admissible maximal normal displacement is zero unless it is set with the
   * `addGap` method. Physically, it models a fracture surface that cannot
   * interpenetrate: with the normals oriented into the crack, a face moving
   * along its normal (`n . u` greater than the admissible gap) would
   * interpenetrate the opposite face and is forbidden, while motion against the
   * normal opens the crack and is free.
   *
   * The constraint is handled by an active-set method implemented in
   * `ConstrainedNewtonSolver`: the candidate rows (one per constrained node,
   * built as in `ImposedNormalDisplacementConstraint`) are stored internally,
   * and the rows of the active set are exposed to the solver as equalities
   * `n_i . u_i = gap_i`. After each non linear solve, the nodes which
   * interpenetrate (`n_i . u_i > gap_i`) are added to the active set and the
   * nodes in traction are removed from it, until it stabilises. The Lagrange multipliers returned by
   * `NonLinearEvolutionProblemImplementationBase::getConstraintMultipliers`
   * are the nodal contact forces divided by the scale factors `h_i` of the
   * active rows.
   *
   * \warning the constrained boundary shall be a true boundary whose normals
   * point outward, as the direction of the inequality presumes that the normals
   * are oriented outward; an exception is thrown otherwise, as in
   * `ImposedNormalDisplacementConstraint` when a non zero normal displacement
   * is imposed. \note the vector dimension of the finite element space must be
   * equal to the spatial dimension of the mesh, as required by
   * buildNormalConstraints, which computes the normals with
   * mfem::CalcOrtho; an exception is thrown otherwise
   * \note the admissible maximal normal displacement can only be set with the
   * `addGap` method, i.e. the constraint shall be instantiated by hand and not
   * built by the `ConstraintFactory`. The gap may be time dependent; a gap
   * which does not depend on the time is obtained by ignoring the time
   * argument. The right-hand side of the active rows is refreshed at the
   * beginning of each time step with the time at the end of the time step, see
   * `AbstractConstraint::updateConstraintValue`
   * \see ImposedNormalDisplacementConstraint
   */
  struct MFEM_MGIS_EXPORT FractureSurfaceConstraint : public ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries forming
     * the fracture surface
     * \warning an exception is thrown if `boundary_attributes` is empty or if
     * one of the identifiers does not correspond to any boundary element of
     * the mesh
     */
    FractureSurfaceConstraint(const FiniteElementDiscretization& fed,
                              std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries
     * forming the fracture surface. Integers are interpreted as boundary
     * identifiers and strings as regular expressions selecting boundaries by
     * names. Both parameters are mutually exclusive.
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if no boundary is selected or if one of
     * the selected boundaries does not correspond to any boundary element of
     * the mesh
     * \see ConstraintFactory
     */
    FractureSurfaceConstraint(const FiniteElementDiscretization& fed,
                              const Parameters& params);
    /*!
     * \brief set the admissible maximal normal displacement in 2D
     * \param[in, out] ctx: execution context
     * \param[in] gap: function returning the admissible maximal normal
     * displacement `gap(x, y, t)` at the time `t`, where `(x, y)` are the
     * coordinates of the boundary node associated with each constrained row
     * \note a gap which does not depend on the time is obtained by ignoring
     * the time argument
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not two dimensional or if the evaluation of the gap at the time zero
     * fails
     */
    [[nodiscard]] bool addGap(Context& ctx,
                std::function<real(real, real, real)> gap) noexcept;
    /*!
     * \brief set the admissible maximal normal displacement in 3D
     * \param[in, out] ctx: execution context
     * \param[in] gap: function returning the admissible maximal normal
     * displacement `gap(x, y, z, t)` at the time `t`, where `(x, y, z)` are
     * the coordinates of the boundary node associated with each constrained
     * row
     * \note a gap which does not depend on the time is obtained by ignoring
     * the time argument
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not three dimensional or if the evaluation of the gap at the time
     * zero fails
     */
    [[nodiscard]] bool addGap(Context& ctx,
                std::function<real(real, real, real, real)> gap) noexcept;
    //! \brief deleted copy constructor
    FractureSurfaceConstraint(const FractureSurfaceConstraint&) = delete;
    //! \brief deleted copy assignment operator
    FractureSurfaceConstraint& operator=(const FractureSurfaceConstraint&) =
        delete;
    //! \brief move constructor
    FractureSurfaceConstraint(FractureSurfaceConstraint&&) = default;
    //! \brief move assignment operator
    FractureSurfaceConstraint& operator=(FractureSurfaceConstraint&&) = default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    bool isUnilateral() const noexcept override;
    OptionalReference<const mfem::SparseMatrix> getCandidateConstraintMatrix()
        const noexcept override;
    bool updateConstraintValue(Context& ctx, const real t) noexcept override;
    std::optional<bool> updateActiveSet(
        Context& ctx, const mfem::Vector& u) noexcept override;
    std::optional<bool> releaseTensileRows(Context& ctx,
                                           const mfem::Vector& row_multipliers,
                                           const real tolerance) noexcept override;
    /*!
     * \brief restore the active set of the beginning of the time step and
     * discard the row gaps, which are recomputed during the next resolution,
     * see `AbstractConstraint::revert`
     */
    void revert() override;
    //! \brief save the active set, which is restored by `revert`
    void update() override;
    //! \brief destructor
    ~FractureSurfaceConstraint() override;

   private:
    /*!
     * \brief rebuild the exposed constraint data (matrix, row starts and
     * right-hand side) from the active set
     * \note this method allocates: it is not marked `noexcept` so that an
     * allocation failure is reported by the `catch (...)` handlers of the
     * callers instead of terminating the process
     */
    void rebuildExposedData();
    /*!
     * \brief compute the scaled admissible maximal normal displacement
     * `h_i gap_i(t)` of each candidate row
     * \param[in] t: time at the end of the time step
     * \throws std::runtime_error if the evaluation of the gap fails
     */
    void computeRowGaps(const real t);
    /*!
     * \brief refresh the right-hand side of the exposed constraints from the
     * scaled gaps of the active rows
     */
    void fillExposedRHS() noexcept;
    //! \brief identifiers of the constrained boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief block structure of the candidate matrix
    mfem::Array<int> candidate_row_starts;
    //! \brief the full candidate constraint matrix, holding one row per
    //! constrained node (the same rows as
    //! `ImposedNormalDisplacementConstraint`)
    std::unique_ptr<mfem::SparseMatrix> candidate_matrix;
    //! \brief scale factor of each candidate row, i.e. the norm of each row of
    //! the candidate matrix
    std::vector<real> row_scales;
#ifdef MFEM_USE_MPI
    //! \brief communicator, parallel computations only
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */
    //! \brief spatial dimension of the mesh
    size_type mesh_dimension;
    //! \brief coordinates of the boundary node associated with each candidate
    //! row
    std::vector<mfem::Vector> row_coordinates;
    //! \brief scaled admissible maximal normal displacement `h_i gap_i(t)` of
    //! each candidate row, at the time at the end of the last time step
    std::vector<real> row_gaps;
    //! \brief the active set, one boolean per candidate row
    std::vector<char> active_rows;
    //! \brief the active set at the beginning of the time step
    std::vector<char> saved_active_rows;
    //! \brief admissible maximal normal displacement, as a function of the
    //! coordinates of the boundary node and of the time, if any
    std::function<real(const mfem::Vector&, const real)> gap_function;
    //! \brief the exposed constraint matrix, holding the rows of the active set
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief block structure of the exposed constraint matrix
    mfem::Array<int> row_starts;
    //! \brief right-hand side of the exposed constraints
    mfem::Vector constraint_rhs;
    //! \brief work vector used to compute the gaps `n_i . u_i`
    mutable mfem::Vector gap_work;
  };  // end of struct FractureSurfaceConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_FRACTURESURFACECONSTRAINT_HXX */
