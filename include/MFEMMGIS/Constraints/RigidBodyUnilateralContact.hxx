/*!
 * \file   include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx
 * \brief  This file declares the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX

#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ConstraintBase.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;
  struct Parameters;

  /*!
   * \brief a unilateral multi-point constraint describing the contact of a
   * boundary on a rigid body
   *
   * The rigid body is described by a body deriving from
   * AbstractRigidBody2D or AbstractRigidBody3D, provided with the
   * `defineRigidBody` method: analytic bodies (line, circle and ellipse in
   * 2D, plane, sphere and ellipsoid in 3D), which may carry a prescribed
   * rigid-body motion (RigidBodyMotion2D and RigidBodyMotion3D), and the
   * general fallback defined by an implicit surface
   * (GeneralRigidBody2D and GeneralRigidBody3D), which is built by the
   * `defineRigidBodyOuterSurface` method and preserves the behaviour of the
   * first versions of this constraint. The body provides, for a point `x` of
   * the global frame and a time `t`, the signed distance `d(x, t)` to its
   * outer surface, positive as long as `x` does not penetrate the body, and
   * the outward unit normal `n(x, t)` of the outer surface.
   *
   * For each node `i` of the contacted boundary, with `x_i` the reference
   * position of the node, the contact normal is
   *
   * ```
   * n_r,i = sigma_i n(x_i, t_n)
   * ```
   *
   * where `sigma_i` is -1, as the normal of a body points outward, and `t_n`
   * is the initial time under the small strain hypothesis and the time at
   * the end of the time step under the finite strain hypothesis, which is
   * the default: the normal is then evaluated again at the beginning of each
   * resolution, as the gap, see the warning below. The sign of the function
   * given to `defineRigidBodyOuterSurface` is free. In this case, `sigma_i`
   * is the sign of `n(x_i, 0) . n_b,i`, with `n_b,i` the outward unit normal
   * of the elastic boundary: the contacted boundary must then face the rigid
   * body. The gap between the node and the rigid body outer surface at time
   * `t` is
   *
   * ```
   * g_i(t) = -sigma_i d(x_i, t)
   * ```
   *
   * which is positive as long as the node does not penetrate the body. The
   * constraint reads
   *
   * ```
   * n_r,i . u_i <= g_i(t, u_i)
   * ```
   *
   * : the node may move away from the rigid body freely, but it cannot
   * penetrate it. By default the gap is measured at the deformed position of
   * the node, `g_i(t, u_i) = n_r,i . u_i - sigma_i d(x_i + u_i, t)`, so that
   * the nodes of the active set lie on the rigid body outer surface at the
   * end of the time step, which is consistent with finite strains; the small
   * strain hypothesis, under which the gap is measured at the reference
   * position of the node, `g_i(t, u_i) = g_i(t)`, is an option set with the
   * `setSmallStrainHypothesis` method. The constraint is handled by the same
   * active-set method as `FractureSurfaceConstraint`: the rows of the active
   * set are exposed to the solver as equalities
   * `h_i n_r,i . u_i = h_i g_i(t, u_i)`, where `h_i` is the boundary element
   * scale of the node, the gap being refreshed at each active-set iteration
   * until the nodes lie on the rigid body outer surface. If `lambda_i` is the
   * multiplier of an active row, the contact force on the node is
   * `h_i lambda_i`.
   *
   * \warning the direction of the contact normal depends on the strain
   * hypothesis: under the small strain hypothesis, it is frozen: it is
   * evaluated once, at the reference position of each node and at the
   * initial time. Under the finite strain hypothesis, which is the default,
   * it follows the motion of the rigid body and the deformation of the
   * structure: it is evaluated again at the beginning of each resolution, at
   * the reference position of the nodes and at the time at the end of the
   * time step, as the gap, then refreshed at the deformed position of the
   * contact at each active-set iteration and, when the constraint is
   * enforced by Lagrange multipliers, at each Newton iteration, until the
   * direction of the constraint is consistent with the position of the
   * contact point (consistent linearization, issue #582): the residual
   * driven to zero by the Newton iteration is then the residual of the
   * continuous constraint, whose tangent contains the curvature term
   * assembled by the enforcement, see
   * `AbstractConstraint::accumulateCurvatureHessian`. The normal is then
   * exact for a flat punch
   * translating without rotating, for which the deformed and reference
   * normals coincide, and the evolution of the normal within the time step
   * remains a small sliding linearization: the body configuration is
   * evaluated at the time at the end of the time step. Under the small strain
   * hypothesis, if the rigid body starts far from its final position, e.g. if
   * it translates or rotates
   * toward the structure, the frozen normal can differ from the normal of
   * the outer surface at the contact point and the result can be
   * significantly wrong
   * \note the motion of the rigid body can be added after the rigid body has
   * been given to the constraint, with the addMotion method of any handle
   * sharing the body: the normal is then evaluated again, still at the
   * reference position of the nodes and at the initial time, at the
   * beginning of the next time step
   * \warning the contacted boundary shall be a true boundary whose normals
   * point outward, as the orientation of the rigid body normal presumes that
   * the boundary normals are oriented outward; an exception is thrown otherwise
   * \note the vector dimension of the finite element space must be equal to
   * the spatial dimension of the mesh; an exception is thrown otherwise
   * \note the rigid body can be provided with the `defineRigidBody` or
   * `defineRigidBodyOuterSurface` method, or built by the constructor taking
   * the parameters of the constraint, which supports the rigid bodies
   * registered in the RigidBodyFactory and the rigid bodies registered in
   * the mesh discretization with MeshDiscretization::addRigidBody; the
   * rigid bodies built by an implicit surface depending on the coordinates
   * can only be provided with `defineRigidBody` or
   * `defineRigidBodyOuterSurface`
   * \see FractureSurfaceConstraint
   */
  struct MFEM_MGIS_EXPORT RigidBodyUnilateralContact : public ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the unilateral contact is prescribed
     * \warning an exception is thrown if `boundary_attributes` is empty or if
     * one of the identifiers does not correspond to any boundary element of
     * the mesh. The rigid body shall be defined with `defineRigidBody` or
     * `defineRigidBodyOuterSurface` before the constraint is added to the
     * problem, else a failure is registered when the constraint values are
     * updated
     */
    RigidBodyUnilateralContact(const FiniteElementDiscretization& fed,
                               std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Body`: the rigid body on which the contact is prescribed. It shall
     *   be a dictionary with a unique entry, whose key is the name of a
     *   rigid body registered in the RigidBodyFactory and whose value is the
     *   dictionary of the parameters of this rigid body, e.g.
     *   `{"Circle", {{"Center", {0.0, 0.0}}, {"Radius", 1.0}}}`, or the name
     *   of a rigid body previously registered in the mesh discretization
     *   with MeshDiscretization::addRigidBody, e.g. `"punch"`;
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries
     * on which the unilateral contact is prescribed. Integers are
     * interpreted as boundary identifiers and strings as regular expressions
     * selecting boundaries by names. Both parameters are mutually exclusive.
     * - `SmallStrainHypothesis` (optional, boolean): if true, the gap is
     * measured at the reference position of the boundary nodes and the
     * contact normal is frozen at its initial evaluation; if false,
     * the default, the gap is measured at the deformed position of the nodes
     * and the contact normal follows the motion of the rigid body, see the
     * class documentation
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if the `Body` parameter is missing, if
     * it is neither a dictionary nor a string, if the rigid body cannot be
     * built or found in the mesh discretization, if its spatial dimension
     * differs from the spatial dimension of the mesh, or if no boundary is
     * selected
     * \note the rigid body built by an implicit surface depending on the
     * coordinates cannot be described by the parameters of the
     * ConstraintFactory; it shall be defined with `defineRigidBody` or
     * `defineRigidBodyOuterSurface`
     * \see ConstraintFactory
     */
    RigidBodyUnilateralContact(Context& ctx,
                               const FiniteElementDiscretization& fed,
                               const Parameters& params);
    /*!
     * \brief define the rigid body on which the contact is prescribed, in 2D
     * \param[in, out] ctx: execution context
     * \param[in] b: the rigid body
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not two dimensional, if the normal of the rigid body vanishes or if
     * it is orthogonal to the boundary normal at one of the constrained nodes
     */
    [[nodiscard]] bool defineRigidBody(Context& ctx,
                         std::unique_ptr<AbstractRigidBody2D> b) noexcept;
    /*!
     * \brief define the rigid body on which the contact is prescribed, in 3D
     * \param[in, out] ctx: execution context
     * \param[in] b: the rigid body
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not three dimensional, if the normal of the rigid body vanishes or
     * if it is orthogonal to the boundary normal at one of the constrained
     * nodes
     */
    [[nodiscard]] bool defineRigidBody(Context& ctx,
                         std::unique_ptr<AbstractRigidBody3D> b) noexcept;
    /*!
     * \brief define the rigid body on which the contact is prescribed, from a
     * handle built by the `RigidBodyFactory`
     * \param[in, out] ctx: execution context
     * \param[in] b: the rigid body
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the
     * dimension of the rigid body differs from the spatial dimension of the
     * mesh
     */
    [[nodiscard]] bool defineRigidBody(Context& ctx, RigidBodyHandle b) noexcept;
    /*!
     * \brief set the small strain hypothesis
     * \param[in] b: if true, the gap is measured at the reference position of
     * the boundary nodes and the contact normal is frozen at its initial
     * evaluation; if false, the default, the gap is measured at the
     * deformed position of the nodes, which is consistent with finite
     * strains, and the contact normal follows the motion of the rigid body
     * \note this method shall be called before the constraint is added to the
     * problem
     */
    void setSmallStrainHypothesis(const bool b);
    /*!
     * \brief define the outer surface of the rigid body in 2D
     * \param[in, out] ctx: execution context
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y, t) = 0`
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`
     * \note this method is a convenience wrapper building a
     * GeneralRigidBody2D from the implicit surface; the rigid body may be
     * defined with `defineRigidBody` instead
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not two dimensional, if the gradient of `f` vanishes at one of the
     * constrained nodes or if it is orthogonal to the boundary normal at one
     * of the constrained nodes
     */
    [[nodiscard]] bool defineRigidBodyOuterSurface(
        Context& ctx,
        std::function<real(real, real, real)> f,
        std::function<real(real, real, real)> df_dx,
        std::function<real(real, real, real)> df_dy) noexcept;
    /*!
     * \brief define the outer surface of the rigid body in 3D
     * \param[in, out] ctx: execution context
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y, z, t) = 0`
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`
     * \param[in] df_dz: function defining the derivative of `f` with respect
     * to `z`
     * \note this method is a convenience wrapper building a
     * GeneralRigidBody3D from the implicit surface; the rigid body may be
     * defined with `defineRigidBody` instead
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the mesh
     * is not three dimensional, if the gradient of `f` vanishes at one of the
     * constrained nodes or if it is orthogonal to the boundary normal at one
     * of the constrained nodes
     */
    [[nodiscard]] bool defineRigidBodyOuterSurface(
        Context& ctx,
        std::function<real(real, real, real, real)> f,
        std::function<real(real, real, real, real)> df_dx,
        std::function<real(real, real, real, real)> df_dy,
        std::function<real(real, real, real, real)> df_dz) noexcept;
    //! \brief deleted copy constructor
    RigidBodyUnilateralContact(const RigidBodyUnilateralContact&) = delete;
    //! \brief deleted copy assignment operator
    RigidBodyUnilateralContact& operator=(const RigidBodyUnilateralContact&) =
        delete;
    //! \brief move constructor
    RigidBodyUnilateralContact(RigidBodyUnilateralContact&&) = default;
    //! \brief move assignment operator
    RigidBodyUnilateralContact& operator=(RigidBodyUnilateralContact&&) =
        default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    bool isUnilateral() const noexcept override;
    const mfem::SparseMatrix* getCandidateConstraintMatrix()
        const noexcept override;
    bool updateConstraintValue(Context& ctx, const real t) noexcept override;
    std::optional<bool> updateActiveSet(
        Context& ctx, const mfem::Vector& u) noexcept override;
    /*!
     * \brief refresh the rows of the constraint at the current estimate of
     * the unknowns, without changing the active set
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     * \note under the finite strain hypothesis, the contact normal and the
     * gap are refreshed at the deformed position of the nodes, so that the
     * residual of the exposed rows is the residual of the continuous
     * constraint: the Newton iteration on the coupled system is then
     * consistent with the dependence of the rows on the unknowns, and the
     * curvature term assembled by the enforcement is its exact tangent. This
     * method is called at each Newton iteration by
     * `ConstrainedNewtonSolver`, for the constraints enforced by Lagrange
     * multipliers; the active set is left untouched: it is decided by
     * `updateActiveSet` at the active-set iterations. Under the small strain
     * hypothesis the rows are constant with respect to the unknowns and this
     * method does nothing.
     * \see AbstractConstraint::refreshConstraintRows
     */
    bool refreshConstraintRows(Context& ctx,
                               const mfem::Vector& u) noexcept override;
    std::optional<bool> releaseTensileRows(Context& ctx,
                                           const mfem::Vector& row_multipliers,
                                           const real tolerance) noexcept override;
    /*!
     * \brief accumulate the curvature term of the consistent linearization of
     * the active contact rows into a matrix
     * \param[in, out] hessian: the matrix is accumulated as
     * `hessian += sum_i lambda_i h_i sigma_i Hess d(x_i + u_i, t)`, where
     * `d(x, t)` is the signed distance to the rigid body outer surface,
     * `lambda_i` the multiplier of the `i`-th active row, `h_i` its scale and
     * `sigma_i` its orientation factor, see the class documentation
     * \param[in] row_multipliers: Lagrange multipliers of the active rows, in
     * the order of the rows of `getConstraintMatrix`
     * \param[in] u: current estimate of the unknowns
     * \note the term vanishes under the small strain hypothesis, the gap
     * being measured at the reference position of the nodes, and for the
     * bodies which do not provide the curvature of the signed distance, such
     * as the flat bodies and the general bodies: the linearization is then
     * incomplete (quasi-Newton), the contact normal still following the
     * deformed position of the nodes, see the class documentation and
     * AbstractRigidBody2D::distanceHessian
     */
    void accumulateCurvatureHessian(mfem::SparseMatrix& hessian,
                                    const mfem::Vector& row_multipliers,
                                    const mfem::Vector& u)
        const noexcept override;
    /*!
     * \brief restore the active set of the beginning of the time step and
     * discard the row gaps and the cached time, which are recomputed during
     * the next resolution, see `AbstractConstraint::revert`
     */
    void revert() override;
    //! \brief save the active set, which is restored by `revert`
    void update() override;
    //! \brief destructor
    ~RigidBodyUnilateralContact() override;

   private:
    /*!
     * \brief set the rigid body and build the candidate rows
     * \param[in, out] ctx: execution context
     * \param[in] b: the rigid body
     * \param[in] orient_normals: see `buildCandidateRows`
     * \return true on success, false on failure
     */
    bool setRigidBody(Context& ctx,
                      RigidBodyHandle b,
                      const bool orient_normals);
    /*!
     * \brief build the candidate rows from the rigid body: the normal of each
     * row is the normal of the rigid body outer surface at the associated
     * node, at the initial time, oriented as documented and scaled by the
     * boundary element scale of the node
     * \param[in, out] ctx: execution context
     * \param[in] orient_normals: if true, the normal of the rigid body is
     * oriented with the normal of the elastic boundary. If false, the normal
     * of the rigid body is known to be outward
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the
     * normal of the rigid body vanishes or if it is orthogonal to the boundary
     * normal at one of the constrained nodes while being oriented
     */
    bool buildCandidateRows(Context& ctx, const bool orient_normals);
    /*!
     * \brief re-evaluate the normal of the rigid body outer surface at the
     * reference position of the nodes and at the current time, and rebuild
     * the candidate rows with it: the contact normal follows the motion of
     * the rigid body
     * \param[in, out] ctx: execution context
     * \return true on success, false on failure
     * \note this method is called by `updateConstraintValue` under the finite
     * strain hypothesis only: under the small strain hypothesis, the contact
     * normal is frozen at its initial evaluation. The sigmas and the row
     * scales are kept: they are fixed by the initial evaluation of the
     * normals, see `buildCandidateRows`
     * \warning it fails and a message is registered in the context if the
     * normal of the rigid body vanishes at one of the contacted boundary
     * nodes
     */
    bool refreshContactNormals(Context& ctx);
    /*!
     * \brief re-evaluate the distances and the contact normals at the
     * deformed position of the nodes, rebuild the candidate rows with them
     * and refresh the row gaps: the geometry part shared by `updateActiveSet`
     * and `refreshConstraintRows`, under the finite strain hypothesis
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \param[out] distances: signed distance to the rigid body outer surface
     * at the deformed position of the nodes, one entry per candidate row
     * \param[out] normal_change: largest change of the contact normal since
     * the previous refresh
     * \return true on success, false on failure
     * \note the candidate rows, the stored normals and the row gaps are
     * committed on success only, so that a failure leaves the constraint
     * unchanged, as in `updateActiveSet`, see the A33 audit finding
     * \warning it fails and a message is registered in the context if the
     * signed distance to the rigid body outer surface is not finite at one of
     * the contacted boundary nodes
     */
    bool refreshRowGeometry(Context& ctx, const mfem::Vector& u,
                            std::vector<real>& distances,
                            real& normal_change) noexcept;
    /*!
     * \brief compute the scaled gap `-h_i sigma_i d(x_i, t)` of each candidate
     * row, at the reference position of the boundary nodes
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the
     * signed distance to the rigid body outer surface is not finite at one of
     * the contacted boundary nodes
     */
    bool computeRowGaps(Context& ctx, const real t,
                        const std::vector<real>& row_sigmas,
                        std::vector<real>& row_gaps_out) noexcept;
    /*!
     * \brief rebuild the exposed constraint data (matrix, row starts and
     * right-hand side) from the active set
     * \note this method allocates: it is not marked `noexcept` so that an
     * allocation failure is reported by the `catch (...)` handlers of the
     * callers instead of terminating the process
     */
    void rebuildExposedData();
    /*!
     * \brief refresh the right-hand side of the exposed constraints from the
     * gaps of the active rows
     */
    void fillExposedRHS() noexcept;
    //! \brief identifiers of the contacted boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief spatial dimension of the mesh
    size_type mesh_dimension;
    //! \brief number of true degrees of freedom of the finite element space
    size_type true_vsize;
#ifdef MFEM_USE_MPI
    //! \brief communicator, only defined in parallel computations
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */
    //! \brief scale factor of each candidate row, i.e. the norm of the
    //! boundary normal row built by buildNormalConstraints, or of the
    //! sum of these rows if the node belongs to several boundaries
    std::vector<real> row_scales;
    //! \brief reference position of the boundary node associated with each
    //! candidate row
    std::vector<mfem::Vector> row_coordinates;
    //! \brief degrees of freedom of the boundary node associated with each
    //! candidate row, ordered by component
    std::vector<std::vector<int>> row_dofs;
    //! \brief outward unit normal of the elastic boundary at the node
    //! associated with each candidate row, ordered by component
    std::vector<mfem::Vector> row_boundary_normals;
    //! \brief the candidate constraint matrix, holding one row per contacted
    //! node; empty until the rigid body is defined
    std::unique_ptr<mfem::SparseMatrix> candidate_matrix;
    //! \brief scaled gap of each candidate row. Under the small strain
    //! hypothesis, it is the scaled gap `-h_i sigma_i d(x_i, t)` at the
    //! reference position of the boundary nodes, at the time at the end of
    //! the last time step. Otherwise, it is refreshed by `updateActiveSet`
    //! with the scaled gap `h_i (n_r,i . u_i - sigma_i d(x_i + u_i, t))` at
    //! the deformed position of the nodes, from the last active-set iteration
    std::vector<real> row_gaps;
    //! \brief orientation factor `sigma_i` of each candidate row
    std::vector<real> row_sigmas;
    //! \brief contact normal `n_r,i = sigma_i n / |n|` of each candidate row,
    //! dense and unit, as stored in the rows of `candidate_matrix` (whose
    //! entries are `row_scales` times these values). Under the small strain
    //! hypothesis it is the normal at the reference position of the nodes;
    //! under the finite strain hypothesis `updateActiveSet` refreshes it with
    //! the normal at the deformed position of the nodes, and the previous
    //! value is kept to detect that the refresh has settled
    std::vector<mfem::Vector> row_normals;
    //! \brief the active set, one boolean per candidate row
    std::vector<char> active_rows;
    //! \brief the active set at the beginning of the time step
    std::vector<char> saved_active_rows;
    //! \brief the rigid body on which the contact is prescribed, if defined
    std::optional<RigidBodyHandle> rigid_body;
    //! \brief motion version of the rigid body when the candidate rows were
    //! built. It is compared with RigidBodyHandle::motionVersion to detect
    //! that a motion has been added after the rigid body was given to the
    //! constraint, in which case the candidate rows are refreshed
    size_type motion_version;
    //! \brief if true, the normal of the rigid body is oriented with the
    //! normal of the elastic boundary, as the sign of the implicit surface
    //! given to defineRigidBodyOuterSurface is free; if false, the normal of
    //! the rigid body is known to be outward
    bool orient_normals;
    //! \brief the small strain hypothesis: if true, the gap is measured at
    //! the reference position of the boundary nodes; if false, the default,
    //! the gap is measured at the deformed position of the nodes
    bool small_strain;
    //! \brief time at the end of the last time step, set by
    //! `updateConstraintValue`
    real current_time;
    //! \brief the exposed constraint matrix, holding the rows of the active set
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief block structure of the exposed constraint matrix
    mfem::Array<int> row_starts;
    //! \brief right-hand side of the exposed constraints
    mfem::Vector constraint_rhs;
    //! \brief largest distance between the nodes of the active set and the
    //! rigid body outer surface at the previous active-set iteration, infinite
    //! if it can not be compared to the one of the current iteration, i.e. at
    //! the first iteration or if the active set has changed in between
    real previous_gap_error = std::numeric_limits<real>::infinity();
    //! \brief largest change of the contact normal between two consecutive
    //! active-set iterations, infinite if it can not be compared to the one of
    //! the current iteration, i.e. at the first iteration or if the active set
    //! has changed in between; it drives the convergence of the normal
    //! iteration, see `updateActiveSet`
    real previous_normal_change = std::numeric_limits<real>::infinity();
    //! \brief if rows have been released since the last call to
    //! `updateActiveSet`
    bool has_released_rows = false;
    //! \brief work vector used to compute the gaps `h_i n_r,i . u_i`
    mutable mfem::Vector gap_work;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX */
