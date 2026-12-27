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
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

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
   * Coulomb friction is selected by the optional `FrictionModel` parameter.
   * The friction law is the augmented Lagrangian law of the stabilized
   * Lagrangian formulation of the contact-friction problem, as described in
   * the Code_Aster reference R5.03.52. For each active node, with `n_r,i`
   * the contact normal at the deformed position of the node, `P_i >= 0` the
   * normal contact force, `mu` the friction coefficient and `rho_t_bar` the
   * augmentation parameter, the law reads, with `s_i` the slip, i.e. the
   * tangential component, with respect to `n_r,i`, of the displacement of
   * the node with respect to the rigid body outer surface since the
   * beginning of the time step, `Lambda_i` the friction semi-multiplier,
   * lagged across the internal solves, and `h_i = Lambda_i + rho_t_bar s_i`
   * the augmented tangential semi-multiplier: the slip is
   * `s_i = P_i^tau (u_i - u_ref,i - d_i)`, `u_ref,i` the displacement of the
   * node at the beginning of the time step and `d_i` the displacement of
   * the body material point at the reference position of the node over the
   * time step, see `setup`: a rigid body which carries a motion therefore
   * drags the contacted structure, its surface velocity entering the slip,
   * while the slip of a fixed body is measured in its own frame. Then:
   *
   * - the node sticks when `|h_i| <= 1` and slips otherwise: a sticking
   *   node exposes its `dim - 1` tangential rows `t_k . u = t_k . u_ref`,
   *   whose multipliers are the tangential constraint forces, the
   *   monolithic stick friction force of R5.03.52; a slipping node carries
   *   the saturated friction force `mu P_i h_i / |h_i|`, added to the
   *   residual, with the direction evaluated LIVE at the current estimate
   *   of the unknowns, as in the production mode of R5.03.52
   *   (ALGO_RESO_FROT='NEWTON'): the friction force opposes the slip and
   *   saturates at the Coulomb bound `mu P_i`;
   * - the semi-multiplier is updated by the projection onto the unit ball
   *   `Lambda_i <- Proj(h_i)` after each internal solve, which is the fixed
   *   point of the augmented Lagrangian iteration: at the fixed point the
   *   slip vanishes in stick and the friction force saturates at the bound,
   *   opposite to the slip, in slip, so that the Coulomb law is exact; the
   *   stick semi-multiplier is read from the tangential multipliers of the
   *   coupled system, not lagged;
   * - the consistent tangent of the friction force, added to the jacobian,
   *   reads `mu P_i rho_t_bar P_i^tau` in stick and
   *   `mu P_i rho_t_bar (P_i^tau - tau_i (x) tau_i) / |h_i|` in slip,
   *   `P_i^tau = I - n_r,i (x) n_r,i^T` the tangent plane projector and
   *   `tau_i = h_i / |h_i|`: both terms are positive semi-definite. The
   *   rotation of the tangent plane with the displacement is neglected, as
   *   in R5.03.52, and the stick/slip status and the normal force setting
   *   the bound are updated at the active-set iterations, like the contact
   *   status; see `ConstrainedNewtonSolver` and issue #582.
   *
   * The normal force `P_i` is an unknown of the coupled system when the
   * constraint is enforced by Lagrange multipliers. When it is enforced by
   * elimination, it is recovered from the residual at each Newton step, so
   * that the estimate used by the friction law is self-consistent with the
   * load it generates.
   *
   * The chatter-treatment layer, selected by the `ChatterTreatment`
   * parameter (`"CodeAster2026"`; `"None"` is the default and deactivates
   * the layer), reproduces the
   * chatter-treatment layer of the reference algorithm (R5.03.52, chapter 8,
   * `mm_cycl_*`): the period-2 orbits of the contact and friction statuses,
   * which the unfrozen active-set iteration falls into at the marginal nodes
   * of the contact and shear fronts, are detected from the history of the
   * statuses and treated, as in the reference:
   * - the contact/open cycling (`d1`): the contact status of the cycling
   *   rows is frozen to the previous one for the next active-set iteration,
   *   so that the membership updates do not chase the orbit; the grazing
   *   rows, whose normal force vanishes with respect to the largest one, are
   *   left free, the contact criterion being ignored for them as in the
   *   reference; the search of an optimal contact penalty coefficient which
   *   makes the statuses agree (`search_opt_coef`) has no counterpart here:
   *   the contact is enforced by exact rows and no contact augmentation
   *   parameter exists;
   * - the stick/slip cycling (`d2`): the treatment of the cycling statuses
   *   themselves is disconnected in the reference master branch (the
   *   blending coefficient is one), and it is left as is;
   * - the coefficient adaptation (`mm_cycl_adaf`): the rows cycling between
   *   stick and slip have their friction augmentation parameter adapted per
   *   row, by doubling while the augmented semi-multiplier does not settle
   *   on the targeted side of the Coulomb threshold (halving, then reverting
   *   when a bound of `[1e-8, 1e8]` is reached), the target being read from
   *   the two last values of the augmented semi-multiplier norm; the adapted
   *   parameters are then propagated over the zone, the rows of the
   *   constraint, by the zone bands of the reference (`mm_cycl_prop`);
   * - the slip-direction reversals (`d3`): the reversing rows are forced to
   *   stick, as in the reference. The blending coefficient 0.9 (`alpha_frot`)
   *   of the reference blends the assembled matrices of the frozen-status
   *   rows: here the forced-stick row carries its friction force through its
   *   exact tangential rows, so there is no friction tangent left to blend
   *   and the blending has no counterpart.
   *
   * \note the reference evaluates the statuses and applies the layer at
   * each Newton iteration. Here the statuses are evaluated between the
   * internal solves, by the active-set and friction-state updates: the
   * history and the treatments act at this cadence, which is the cadence at
   * which the rows of the friction law can change without rebuilding the
   * enforcement data in the middle of a solve. The detection and the
   * treatments are those of the reference; the cadence is the one of this
   * implementation.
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
   * \note a contact row acting wholly on the degrees of freedom handled by
   * the Dirichlet boundary conditions is withheld: it is determined by the
   * boundary condition itself and its contact force is the boundary
   * reaction. A row acting partially on them is not withheld yet: it hits
   * the enforcement guard, which reports an error naming the constraint, the
   * row and the degree of freedom, see rebuildExposedData and finding 3.2 of
   * the audit of the RigidBodyContact code
   * \see FractureSurfaceConstraint
   */
  struct MFEM_MGIS_EXPORT RigidBodyUnilateralContact
      : public ContactConstraintBase {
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
     * - `FrictionModel` (optional): the friction model, whose value is a
     * dictionary with a single entry, the name of the model, associated with
     * a dictionary of the parameters of the model, e.g.
     * `{"FrictionModel", mfem_mgis::dict{{"Coulomb",
     * mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}`. The only valid model
     * is `Coulomb`, whose dictionary accepts the required
     * `FrictionCoefficient` key, associated with a strictly positive value,
     * the optional `Method` key, selecting the friction resolution method,
     * `AugmentedLagrangian` by default, and the required
     * `AugmentationParameter` key, associated with a strictly positive
     * value, which is the augmentation parameter of the augmented Lagrangian
     * augmentation parameter of the augmented Lagrangian friction law. Any
     * other form is rejected when the constraint is created. The contact is
     * frictionless when the parameter is absent
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * - `ChatterTreatment` (optional): the chatter-treatment layer breaking
     * the period-2 orbits of the contact and friction statuses, as in the
     * reference algorithm (R5.03.52, chapter 8, `mm_cycl_*`). The valid
     * values are `None`, which deactivates the layer and is the default, and
     * `CodeAster2026`; any other value, and any other form, is rejected when
     * the constraint is created or when the treatment is set by
     * `setChatterTreatment`. See the class documentation
     * \warning an exception is thrown if the `Body` parameter is missing, if
     * it is neither a dictionary nor a string, if the rigid body cannot be
     * built or found in the mesh discretization, if its spatial dimension
     * differs from the spatial dimension of the mesh, if no boundary is
     * selected, if the `FrictionModel` parameter is invalid, or if the
     * `ChatterTreatment` parameter is invalid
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
    [[nodiscard]] bool defineRigidBody(Context& ctx,
                                       RigidBodyHandle b) noexcept;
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
     * \brief set the friction model of the contact
     * \param[in, out] ctx: execution context
     * \param[in] fm: the friction model, a dictionary with a single entry,
     * the name of the model, associated with a dictionary of the parameters
     * of the model, e.g. `{"Coulomb", {{"FrictionCoefficient", 0.7},
     * {"AugmentationParameter", 10.0}}}`. This is the value of the
     * `FrictionModel` parameter of the constructor taking the parameters of
     * the constraint; it shall be called before the constraint is added to
     * the problem
     * \return true on success
     * \warning an exception is registered in the context if the model name is
     * not `Coulomb`, if the `FrictionCoefficient` or `AugmentationParameter`
     * parameter is missing or not strictly positive, or if the dictionary has
     * an unexpected shape
     * \see hasFriction, getFrictionModel
     */
    [[nodiscard]] bool setFrictionModel(Context& ctx,
                                        const Parameters& fm) noexcept;
    /*!
     * \brief set the chatter-treatment layer of the constraint
     * \param[in, out] ctx: execution context
     * \param[in] treatment: the name of the treatment: `None`, which
     * deactivates the layer and is the default, or `CodeAster2026`, the
     * chatter-treatment layer of the reference algorithm (R5.03.52, chapter 8)
     * \return true on success
     * \note the layer is inactive with `None`: the statuses are then updated
     * by the active-set and friction-state updates alone, as without this
     * feature. See the class documentation for the reproduced strategy and
     * the deviations from the reference cadence
     * \warning an exception is registered in the context if the name is
     * neither `None` nor `CodeAster2026`
     * \see hasChatterTreatment, getChatterTreatment
     */
    [[nodiscard]] bool setChatterTreatment(Context& ctx,
                                           std::string_view treatment) noexcept;
    /*!
     * \brief returns true if the chatter-treatment layer is active
     * \see setChatterTreatment
     */
    [[nodiscard]] bool hasChatterTreatment() const noexcept {
      return this->chatter_treatment == "CodeAster2026";
    }
    /*!
     * \brief returns the name of the chatter-treatment layer
     * \return `"None"` when the layer is inactive, which is the default, and
     * `"CodeAster2026"` when it is active
     * \see setChatterTreatment
     */
    [[nodiscard]] const std::string& getChatterTreatment() const noexcept {
      return this->chatter_treatment;
    }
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
    /*!
     * \brief prepare the constraint for the resolution of the time step
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time step
     * \return true on success
     * \note the rigid body outer surface motion is frozen over the step: the
     * displacement of the body material point at the reference position of
     * each contacted node over `[t, t + dt]` is approximated by the body
     * velocity at that position and at `t`, times `dt`, and stored as the
     * master drift of the node, see `initializeFrictionState`. The motion of
     * a body which carries none vanishes, and the slip is then measured in
     * the fixed frame of the body, as without this feature
     */
    [[nodiscard]] bool setup(Context& ctx, const real t,
                             const real dt) noexcept override;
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
    std::optional<bool> releaseTensileRows(
        Context& ctx, const mfem::Vector& row_multipliers,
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
     * \brief returns true if the contact involves friction
     * \return true if the `FrictionModel` parameter was given when the
     * constraint was built by the constructor taking the parameters
     */
    [[nodiscard]] bool hasFriction() const noexcept override;
    /*!
     * \brief get the name of the friction model
     * \return the empty string when the contact is frictionless, the name of
     * the model otherwise, e.g. `"Coulomb"`
     * \see getFrictionCoefficient
     */
    [[nodiscard]] const std::string& getFrictionModel() const noexcept {
      return this->friction_model;
    }
    /*!
     * \brief get the friction coefficient of the Coulomb model
     * \return the friction coefficient, zero when the contact is frictionless
     * \see getFrictionModel
     */
    [[nodiscard]] real getFrictionCoefficient() const noexcept {
      return this->friction_coefficient;
    }
    /*!
     * \brief get the name of the friction resolution method
     * \return the empty string when the contact is frictionless, the name of
     * the method otherwise, e.g. `"AugmentedLagrangian"`
     * \see getFrictionMethod
     */
    [[nodiscard]] const std::string& getFrictionMethod()
        const noexcept override;
    /*!
     * \brief get the augmentation parameter of the friction law
     * \return the augmentation parameter `rho_t_bar` of the augmented
     * Lagrangian friction law, zero when the contact is frictionless
     * \see getFrictionMethod
     */
    [[nodiscard]] real getAugmentationParameter() const noexcept {
      return this->augmentation_parameter;
    }
    /*!
     * \brief get the fixed-point acceleration of the outer iteration of the
     * augmented Lagrangian friction method
     * \return the acceleration selected by the `Acceleration` parameter of
     * the Coulomb friction model, `UAnderson` by default: `UAnderson` and
     * `CrossSecant` extrapolate the sequence of lagged semi-multipliers toward
     * the fixed point of the outer Uzawa iteration, `None` disables it
     * \see getFrictionMethod
     */
    [[nodiscard]] const std::string& getAcceleration() const noexcept {
      return this->friction_acceleration;
    }
    /*!
     * \brief get the relative tolerance of the outer Uzawa iteration
     * \return the tolerance selected by the `UzawaTolerance` parameter of the
     * Coulomb friction model, 1e-9 by default: the outer iteration of the
     * augmented Lagrangian friction method converges when the lagged
     * semi-multipliers stop moving, within this relative tolerance
     * \see getFrictionMethod
     */
    [[nodiscard]] real getUzawaTolerance() const noexcept {
      return this->uzawa_tolerance;
    }
    /*!
     * \brief index of the exposed row of each candidate row, or -1 if the
     * candidate row is not exposed: the exposed rows are the active rows, one
     * normal row per active node, ordered as the candidate rows
     * \return the mapping from the candidate rows to the exposed rows
     * \see getExposedTangentRows
     */
    [[nodiscard]] const std::vector<int>& getExposedNormalRows()
        const noexcept {
      return this->exposed_normal_rows;
    }
    /*!
     * \brief index of the first exposed tangential row of each candidate row,
     * or -1: a sticking active node exposes `mesh_dimension - 1` contiguous
     * tangential rows after its normal row, see rebuildExposedData
     * \return the mapping from the candidate rows to the first exposed
     * tangential row
     * \see getExposedNormalRows
     */
    [[nodiscard]] const std::vector<int>& getExposedTangentRows()
        const noexcept {
      return this->exposed_tangential_rows;
    }
    /*!
     * \brief total force exerted on the structure by the rigid body through
     * the contact at the current state: the sum, over the contacted nodes, of
     * the normal force carried by the normal rows, of the tangential
     * constraint force carried by the tangential rows of the sticking nodes,
     * and of the saturated friction force mu P tau of the slipping nodes,
     * where tau is the slip direction at the current estimate of the
     * unknowns, see addFrictionContribution
     * \param[in] row_multipliers: multipliers conjugate to the exposed rows,
     * in the order of the rows of `getConstraintMatrix`, as returned by
     * `ConstrainedNewtonSolver::getLagrangeMultipliers`: the physical force
     * carried by a row is its multiplier multiplied by the norm of the row
     * \param[in] u: current estimate of the unknowns
     * \return the total reaction, in physical units, of size
     * `mesh_dimension`; in parallel computations the reaction is local to the
     * process and shall be summed over the processes by the caller
     */
    [[nodiscard]] mfem::Vector computeContactReaction(
        const mfem::Vector& row_multipliers,
        const mfem::Vector& u) const noexcept;
    /*!
     * \brief add the friction contribution of the contact to the residual and
     * to the jacobian
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] normal_multipliers: normal contact forces supported by the
     * contacted nodes, associated with the exposed rows of the constraint, in
     * physical units
     * \param[out] residual: residual, to which the friction force is added
     * \param[out] jacobian: jacobian, to which the consistent friction
     * tangent is added
     * \return true on success
     * \note the friction law is the augmented Lagrangian law of the Coulomb
     * model, see the class documentation and
     * ContactConstraintBase::addFrictionContribution. It contributes nothing
     * when the contact is frictionless
     */
    bool addFrictionContribution(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& normal_multipliers,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) noexcept override;
    /*!
     * \brief initialize the friction state at the beginning of a resolution
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step. The slip is
     * the tangential displacement since this state, corrected by the
     * displacement of the rigid body outer surface over the step, see
     * `setup`: a body which carries a motion drags the contacted structure
     * \return true on success
     * \note the semi-multipliers of the nodes which are not in contact are
     * reset, the others are kept, as a good initial guess of the friction
     * state of the new time step. The degrees of freedom handled by the
     * Dirichlet boundary conditions or by the other constraints are left to
     * the constraint machinery: the friction entries of the essential degrees
     * of freedom are removed by the solver, see
     * ConstrainedNewtonSolver::computeResidual (the residual) and
     * ConstrainedNewtonSolver::finalizeFrictionTangent (the friction tangent)
     */
    bool initializeFrictionState(Context& ctx,
                                 const mfem::Vector& u0) noexcept override;
    /*!
     * \brief update the friction state from the solution provided by the last
     * internal solve
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last internal solve
     * \param[in] forces: physical forces conjugate to the exposed rows, in
     * the exposed-row order: the normal forces supported by the contacted
     * nodes, then the tangential constraint forces of the sticking nodes.
     * The augmented Lagrangian law reads the Coulomb bound from the normal
     * forces and the stick semi-multiplier from the tangential ones
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant; this implementation does not use it, see the note below
     * \param[in] slip_tolerance: the slips smaller than this value are not
     * significant; this implementation does not use it, see the note below
     * \param[out] changed: true when a stick/slip status flipped: the
     * tangential rows of the flipping nodes were exposed or removed, the
     * exposed data rebuilt, and the solver shall rebuild the enforcement
     * data. The normal membership is not modified here, it is decided by
     * `updateActiveSet` and `releaseTensileRows`
     * \return true on success
     * \note the semi-multipliers are updated by the projection onto the unit
     * ball of the augmented tangential semi-multipliers, which is the fixed
     * point of the augmented Lagrangian iteration, see the class
     * documentation
     * \note the tolerances passed by the solver are not used: the motion of
     * the semi-multipliers is detected against the Uzawa tolerance of the
     * friction model, and the significance of the normal force is decided by
     * its sign, a non-positive normal force carrying no friction, see
     * `addFrictionContribution`
     */
    bool updateFrictionState(Context& ctx,
                             const mfem::Vector& u,
                             const mfem::Vector& forces,
                             const real force_tolerance,
                             const real slip_tolerance,
                             bool& changed) noexcept override;
    /*!
     * \brief accumulate the coupling of the friction loads to the normal
     * contact multipliers, see ContactConstraintBase
     * \param[in, out] coupling: accumulated as `mu tau` for the slipping
     * active nodes which carry a friction load, tau the live slip direction
     * at the current estimate of the unknowns, in the row of the exposed
     * normal row of the node and without the row scale factor
     * \param[in] row_multipliers: the physical normal forces conjugate to
     * the exposed rows, in the exposed-row order
     * \param[in] u: current estimate of the solution
     * \note this is J_uc^f of the variant 5 linearization of R5.03.52: the
     * friction load mu P tau of a slipping node depends on the normal
     * multiplier P, and the coupled Newton iteration is consistent only if
     * this dependence is linearized. The stick nodes carry their friction
     * force in the tangential rows of the coupled system, which are already
     * coupled by the enforcement, and the open nodes carry no friction
     */
    void accumulateFrictionCoupling(mfem::SparseMatrix& coupling,
                                    const mfem::Vector& row_multipliers,
                                    const mfem::Vector& u)
        const noexcept override;
    /*!
     * \brief store the essential degrees of freedom and rebuild the exposed
     * data, see ContactConstraintBase::notifyEssentialContactDofs
     * \note a candidate row whose acting columns are all essential is
     * withheld from the exposed rows: it is wholly determined by the
     * Dirichlet boundary conditions and the enforcement rejects multiplier
     * rows acting on them. A node whose slip is prescribed has then no
     * tangential row: its friction force is the boundary reaction, stripped
     * from the essential degrees of freedom of the residual, see
     * ConstrainedNewtonSolver::computeResidual. The tangential rows of a
     * node are exposed all-or-nothing: the consumers read them as a
     * contiguous family of `mesh_dimension - 1` rows
     */
    void notifyEssentialContactDofs(const std::vector<size_type>& dofs)
        noexcept override;
    /*!
     * \brief restore the active set and the friction state of the beginning
     * of the time step and discard the row gaps and the cached time, which
     * are recomputed during the next resolution, see
     * `AbstractConstraint::revert`
     * \note the reference displacements, from which the slip is measured, are
     * not restored: they are set by `initializeFrictionState` at the beginning
     * of the next resolution. A prediction running between this `revert` and
     * that initialization, e.g. the friction-aware prediction of issue #593,
     * reads the restored stick/slip statuses with a vanishing slip since the
     * beginning of the time step: its friction loads are then the restored
     * semi-multipliers at the Coulomb bound. The solver re-initializes the
     * friction state immediately after, and the prediction is an initial guess
     * only: the impact is limited to the predictor
     */
    void revert() override;
    //! \brief save the active set and the friction state, which are restored
    //! by `revert`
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
     * \brief parse and validate the friction model dictionary, and store it
     * \param[in] throwing: throwing attribute
     * \param[in] fm: the friction model dictionary, value of the
     * `FrictionModel` parameter
     * \throws std::runtime_error if the dictionary is invalid
     * \note the members are committed on success only: a failure leaves the
     * constraint unchanged
     * \see setFrictionModel
     */
    void parseFrictionModel(attributes::Throwing throwing,
                            const Parameters& fm);
    /*!
     * \brief apply the chatter-treatment layer at the end of a friction-state
     * update
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \param[in] forces: physical forces conjugate to the exposed rows, as in
     * `updateFrictionState`
     * \note this is the reproduction of the chatter-treatment layer of the
     * reference algorithm (R5.03.52, chapter 8, `mm_cycl_*`), selected by the
     * `CodeAster2026` treatment: the statuses of the candidate rows are
     * recorded over the active-set iterations, the period-2 orbits are
     * detected (contact/open, stick/slip and slip-direction reversals) and
     * treated (freezing of the cycling contact statuses, adaptation of the
     * per-row friction augmentation parameter, forced sticking of the
     * reversing slip directions), as described in the class documentation.
     * It is a no-op when the layer is inactive
     * \return true when a forced sticking changed the membership of the
     * tangential rows: the exposed data must be rebuilt
     */
    bool applyChatterTreatment(Context& ctx, const mfem::Vector& u,
                               const mfem::Vector& forces);
    //! \brief clear the chatter-treatment history and the per-row adaptation
    //! state: called at the beginning of each resolution and by `revert`
    void resetChatterState();
    /*!
     * \brief friction augmentation parameter acting on a candidate row
     * \param[in] r: index of the candidate row
     * \return the per-row adapted parameter when the chatter-treatment layer
     * is active and the row was adapted, the global parameter otherwise
     */
    [[nodiscard]] real rowAugmentationParameter(int r) const noexcept;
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
    //! \brief the friction state saved by the last accepted time step: the
    //! augmented tangential semi-multipliers, the stick states and the slip
    //! directions, one entry per candidate row, aligned with
    //! `row_semi_multipliers`, `sticking_rows` and `row_slip_directions`.
    //! Empty until the first call to `update`. They are restored by `revert`,
    //! so that a retry following a discarded resolution does not warm-start
    //! the friction from the unconverged iterate of the discarded resolution
    std::vector<mfem::Vector> saved_row_semi_multipliers;
    std::vector<char> saved_sticking_rows;
    std::vector<mfem::Vector> saved_row_slip_directions;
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
    /*!
     * \brief compute the slip of a candidate row, i.e. the tangential
     * component, with respect to the contact normal at the deformed position
     * of the node, of the displacement since the beginning of the time step
     * \param[in] r: index of the candidate row
     * \param[in] u: current estimate of the solution
     * \return the slip of the node, tangential to the contact plane
     */
    [[nodiscard]] mfem::Vector computeSlip(int r, const mfem::Vector& u) const;
    //! \brief name of the friction model, the empty string when the contact
    //! is frictionless
    std::string friction_model;
    //! \brief friction coefficient of the Coulomb model, zero when the contact
    //! is frictionless
    real friction_coefficient = 0.0;
    //! \brief name of the friction resolution method selected by the Method
    //! parameter of the friction model, `"AugmentedLagrangian"` by default
    std::string friction_method = "AugmentedLagrangian";
    //! \brief augmentation parameter `rho_t_bar` of the augmented Lagrangian
    //! friction law, zero when the contact is frictionless
    real augmentation_parameter = 0.0;
    //! \brief fixed-point acceleration of the outer Uzawa iteration resolving
    //! the lagged semi-multipliers of the augmented Lagrangian friction
    //! method, created by parseFrictionModel when an acceleration is selected:
    //! `UAnderson` by default, null when no acceleration is selected
    std::unique_ptr<AccelerationAlgorithm> acceleration;
    //! \brief name of the fixed-point acceleration of the outer iteration of
    //! the augmented Lagrangian friction method, selected by the Acceleration
    //! parameter of the Coulomb friction model, `UAnderson` by default
    std::string friction_acceleration = "UAnderson";
    //! \brief counter of the outer updates of the augmented Lagrangian
    //! friction method: it drives the acceleration trigger and is reset at
    //! the beginning of each resolution, see initializeFrictionState
    size_type al_outer_iteration = 0;
    //! \brief relative tolerance on the motion of the lagged semi-multipliers
    //! of the outer Uzawa iteration of the augmented Lagrangian friction
    //! method, selected by the UzawaTolerance parameter of the Coulomb
    //! friction model, 1e-9 by default
    real uzawa_tolerance = 1e-9;
    //! \brief displacement of the boundary node associated with each candidate
    //! row at the beginning of the time step, set by `initializeFrictionState`
    std::vector<mfem::Vector> row_reference_displacements;
    //! \brief displacement of the rigid body material point at the reference
    //! position of each candidate row over the time step, set by `setup`: the
    //! slip of the Coulomb friction law is measured with respect to it, so
    //! that a moving body drags the contacted structure, see
    //! `initializeFrictionState`. It vanishes for a body which carries no
    //! motion
    std::vector<mfem::Vector> row_master_drifts;
    //! \brief name of the chatter-treatment layer: `"None"` (the default)
    //! deactivates the layer, `"CodeAster2026"` activates it, see
    //! `setChatterTreatment` and the class documentation
    std::string chatter_treatment = "None";
    //! \brief ring history of the contact (active set) and stick/slip
    //! statuses of each candidate row over the active-set iterations of the
    //! resolution, three slots per row: the detection of the period-2 orbits
    //! reads the last three recorded statuses. Empty when the layer is
    //! inactive
    std::vector<char> chatter_contact_history;
    std::vector<char> chatter_stick_history;
    //! \brief history of the norm of the augmented tangential semi-multiplier
    //! of each candidate row: two slots per row (previous and current), used
    //! to zone the stick/slip orbits and to target the adaptation of the
    //! per-row augmentation parameter
    std::vector<real> chatter_h_norm_history;
    //! \brief previous slip direction of each slipping candidate row, used to
    //! detect the slip-direction reversals: vanishing vectors for the rows
    //! which are not slipping
    std::vector<mfem::Vector> chatter_slip_directions;
    //! \brief friction augmentation parameter acting on each candidate row,
    //! adapted by the layer: equal to the global parameter when the layer is
    //! inactive or the row was not adapted
    std::vector<real> chatter_rho;
    //! \brief friction augmentation parameter of each candidate row before
    //! its adaptation: the base of the bound management of the adaptation,
    //! restored when a bound is reached
    std::vector<real> chatter_rho_base;
    //! \brief number of adaptation steps applied to each candidate row: it
    //! drives the bound management of the adaptation (revert and halving when
    //! a bound is reached)
    std::vector<int> chatter_adaptation_steps;
    //! \brief rows whose contact status is frozen to the previous one for the
    //! next active-set iteration: the cycling contact statuses do not drive
    //! the membership updates. Set by the layer, consumed by
    //! `updateActiveSet` and `releaseTensileRows`
    std::vector<char> chatter_frozen_rows;
    //! \brief rows forced to stick by the layer: the slip-direction reversals
    //! are treated by forcing sticking, as in the reference algorithm
    std::vector<char> chatter_forced_stick_rows;
    //! \brief rows whose slip-direction reversal was treated by a forced
    //! sticking during the resolution: the treatment acts at most once per
    //! row per resolution
    std::vector<char> chatter_d3_applied;
    //! \brief index of the next status slot of the ring history
    int chatter_history_head = 0;
    //! \brief number of statuses recorded in the ring history
    int chatter_history_size = 0;
    //! \brief augmented tangential semi-multiplier of each candidate row, i.e.
    //! the projection of the friction traction onto the unit ball, scaled by
    //! the product of the friction coefficient and of the normal contact
    //! force; it is lagged across the internal solves and updated by the
    //! projection onto the unit ball of the augmented semi-multiplier, see
    //! `updateFrictionState`
    std::vector<mfem::Vector> row_semi_multipliers;
    //! \brief stick state of each candidate row: 1 if the node sticks, i.e. if
    //! the norm of the augmented tangential semi-multiplier is smaller than
    //! or equal to one. The state is decided at the active-set iterations,
    //! like the contact membership: it is frozen during an internal solve,
    //! where the friction force must be a smooth function of the unknowns,
    //! and updated by `updateFrictionState` from the solution provided by the
    //! last internal solve
    std::vector<char> sticking_rows;
    //! \brief slip direction of each candidate row, unit and tangential: it is
    //! the direction of the augmented tangential semi-multiplier when the node
    //! slips, frozen during the internal solve where the friction force reads
    //! mu P tau: in two space dimensions the tangent plane is spanned by the
    //! slip direction, so that the saturated friction force is a constant
    //! load whose direction does not depend on the unknowns, and evaluating
    //! it at each Newton iteration would make the force discontinuous when
    //! the augmented semi-multiplier crosses zero, see `updateFrictionState`
    std::vector<mfem::Vector> row_slip_directions;
    //! \brief index of the exposed row of each candidate row, or -1 if the
    //! candidate row is not active; the exposed rows are the active rows, one
    //! normal row per active node, ordered as the candidate rows
    std::vector<int> exposed_normal_rows;
    //! \brief candidate row of each exposed row, ordered as the exposed rows
    std::vector<int> exposed_candidate_rows;
    //! \brief index of the first exposed tangential row of each candidate
    //! row, or -1: the friction path exposes, after the normal row of every
    //! active node which sticks, `mesh_dimension - 1` tangential rows
    //! enforcing the vanishing slip since the beginning of the time step,
    //! `t_k . u = t_k . u_ref` for an orthonormal tangent basis `t_k` of the
    //! contact plane: the semi-multiplier of the row is the tangential
    //! constraint force, the monolithic stick friction force of R5.03.52 (its
    //! f-row in the sticking phase). A slipping or open row exposes no
    //! tangential row: the friction force is then the saturated load
    //! mu P tau, see addFrictionContribution
    std::vector<int> exposed_tangential_rows;
    //! \brief the essential degrees of freedom of the problem, set by
    //! notifyEssentialContactDofs at the beginning of each enforcement build:
    //! the exposed rows acting only on these degrees of freedom are withheld,
    //! see the method
    std::vector<size_type> contact_essential_dofs;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX */
