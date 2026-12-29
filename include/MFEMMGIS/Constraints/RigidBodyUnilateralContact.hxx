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
   * rigid-body motion (RigidBodyMotion2D and RigidBodyMotion3D), the
   * general fallback defined by an implicit surface
   * (GeneralRigidBody2D and GeneralRigidBody3D), which is built by the
   * `defineRigidBodyOuterSurface` method and preserves the behaviour of the
   * first versions of this constraint, and the mesh-based bodies
   * (MeshRigidBody2D and MeshRigidBody3D), whose outer surface is the
   * boundary of a mesh: the signed distance is the signed minimum distance
   * to the facets and the normal is the facet normal at the closest point,
   * piecewise constant and exact within a facet, the Hessian of the signed
   * distance vanishing within a facet and being unavailable at the edges
   * and at the corners, see MeshRigidBody2D and MeshRigidBody3D. The body provides, for a point `x` of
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
   * tangential component, with respect to `n_r,i`, of the displacement since
   * the beginning of the time step relative to the rigid body, `Lambda_i` the
   * friction semi-multiplier, lagged across the internal solves, and
   * `h_i = Lambda_i + rho_t_bar s_i` the augmented tangential semi-multiplier:
   *
   * - a sticking node slips when its tangential force exceeds `mu P_i`, and a
   *   slipping node sticks when it moves backward, see `updateFrictionState`: a
   *   sticking node exposes its `dim - 1` tangential rows
   *   `t_k . u = t_k . (u_ref + v dt)`, `v` being the velocity of the rigid
   *   body, whose multipliers are the tangential constraint forces, the
   *   monolithic stick friction force of R5.03.52; a slipping node carries
   *   the saturated friction force `mu P_i h_i / |h_i|`, added to the
   *   residual, with the direction evaluated LIVE at the current estimate
   *   of the unknowns, as in the production mode of R5.03.52
   *   (ALGO_RESO_FROT='NEWTON'): the friction force opposes the slip and
   *   saturates at the Coulomb bound `mu P_i`;
   * - the semi-multiplier of a slipping node is updated by
   *   `Lambda_i <- h_i / |h_i|` after each internal solve, which is the fixed
   *   point of the augmented Lagrangian iteration: at the fixed point the
   *   slip vanishes in stick and the friction force saturates at the bound,
   *   opposite to the slip, in slip, so that the Coulomb law is exact; the
   *   stick semi-multiplier is read from the tangential multipliers of the
   *   coupled system, not lagged;
   * - the consistent tangent of the friction force of a slipping node, added
   *   to the jacobian, reads
   *   `mu P_i rho_t_bar (P_i^tau - tau_i (x) tau_i) / |h_i|`,
   *   `P_i^tau = I - n_r,i (x) n_r,i^T` the tangent plane projector and
   *   `tau_i = h_i / |h_i|`: it is positive semi-definite. A sticking node adds
   *   nothing, its friction force being carried by its tangential rows. The
   *   rotation of the tangent plane with the displacement is neglected, as
   *   in R5.03.52, and the stick/slip status is updated at the active-set
   *   iterations, like the contact status; see `ConstrainedNewtonSolver` and
   *   issue #582.
   *
   * The normal force `P_i` is an unknown of the coupled system when the
   * constraint is enforced by Lagrange multipliers. When it is enforced by
   * elimination, it is recovered from the residual at each Newton step, so
   * that the estimate used by the friction law is self-consistent with the
   * load it generates.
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
     * and the optional `Method` key, selecting the friction resolution
     * method, `AugmentedLagrangian` by default. The augmentation parameter
     * of the friction law is deduced from the stiffness of the contacted
     * nodes and of their Coulomb bound, see `updateFrictionState`. Any
     * other form is rejected when the constraint is created. The contact
     * is frictionless when the parameter is absent
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if the `Body` parameter is missing, if
     * it is neither a dictionary nor a string, if the rigid body cannot be
     * built or found in the mesh discretization, if its spatial dimension
     * differs from the spatial dimension of the mesh, if no boundary is
     * selected, or if the `FrictionModel` parameter is invalid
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
     * \brief define the rigid body on which the contact is prescribed, from
     * the boundary facets of a mesh
     * \param[in, out] ctx: execution context
     * \param[in] mesh: the mesh whose boundary facets delimit the outer
     * surface of the rigid body
     * \param[in] boundary_attributes: identifiers of the boundary elements to
     * extract; the whole boundary is extracted if the list is empty
     * \param[in] reverse_normals: if true, the normal of each facet is
     * reversed
     * \return true on success, false on failure
     * \note this method is a convenience wrapper building a
     * MeshRigidBody2D or MeshRigidBody3D from the mesh, depending on its
     * spatial dimension; the rigid body may be defined with `defineRigidBody`
     * instead. The mesh shall be a sequential mesh: in parallel computations
     * the body is built from the same sequential mesh on all the processes,
     * see MeshRigidBody2D and MeshRigidBody3D. A moving body is built with
     * the overload taking a unique pointer, so that the motion can be given
     * at construction time
     * \warning it fails and a message is registered in the context if the
     * spatial dimension of the mesh differs from the spatial dimension of the
     * mesh of the constraint, if the mesh is a parallel mesh, if no facet can
     * be extracted or if the normal of the rigid body vanishes or is
     * orthogonal to the boundary normal at one of the constrained nodes
     * \see MeshRigidBody2D, MeshRigidBody3D
     */
    [[nodiscard]] bool defineRigidBody(
        Context& ctx,
        const mfem::Mesh& mesh,
        std::vector<size_type> boundary_attributes,
        const bool reverse_normals = false) noexcept;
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
     * of the model, e.g. `{"Coulomb", {{"FrictionCoefficient", 0.7}}}`. This
     * is the value of the `FrictionModel` parameter of the constructor
     * taking the parameters of the constraint; it shall be called before
     * the constraint is added to the problem
     * \return true on success
     * \warning an exception is registered in the context if the model name is
     * not `Coulomb`, if the `FrictionCoefficient` parameter is missing or not
     * strictly positive, or if the dictionary has an unexpected shape
     * \see hasFriction, getFrictionModel
     */
    [[nodiscard]] bool setFrictionModel(Context& ctx,
                                        const Parameters& fm) noexcept;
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
    OptionalReference<const mfem::SparseMatrix> getCandidateConstraintMatrix()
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
     * flat bodies. The linearization is incomplete (quasi-Newton) if the
     * curvature is not available, see AbstractRigidBody2D::distanceHessian.
     * This term is only assembled for the constraints enforced by Lagrange
     * multipliers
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
     * \brief get the tolerance of the acceleration of the friction directions
     * \return the tolerance selected by the `UzawaTolerance` parameter of the
     * Coulomb friction model, 1e-9 by default: change of the semi-multipliers
     * under which they are no longer extrapolated. The convergence is decided
     * by the change of the friction forces, see `updateFrictionState`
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
     * \brief initialize the active set at the beginning of a time step
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     * \note nothing is done if a node of any process is already in contact, or
     * if the displacements vanish. Otherwise, the problem starts from the
     * solution of another problem, whose active set is unknown: the nodes which
     * touch or penetrate the rigid body are added to the active set. The first
     * internal solve would otherwise see a structure without contact, which may
     * be free to move. The nodes which should not be in contact are released by
     * `releaseTensileRows`, as usual
     */
    bool initializeActiveSet(Context& ctx,
                             const mfem::Vector& u0) noexcept override;
    /*!
     * \brief initialize the friction state at the beginning of a resolution
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step. The slip is
     * the tangential displacement since this state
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
     * \param[in] stiffnesses: diagonal of the jacobian of the problem, which
     * gives the augmentation of each node, see `computeNodeStiffnesses`
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant: a node slips when its tangential force exceeds the Coulomb
     * bound by more than this value
     * \param[in] slip_tolerance: the slips smaller than this value are not
     * significant: a node sticks when it moves backward by more than this value
     * \param[out] changed: true when a stick/slip status flipped: the
     * tangential rows of the flipping nodes will be exposed or removed by the
     * next call to `updateActiveSet`, and the solver shall rebuild the
     * enforcement data. The normal membership is not modified here, it is
     * decided by `updateActiveSet` and `releaseTensileRows`
     * \param[out] variation: square of the norm of the variation of the
     * friction forces due to the update of their directions, before any
     * acceleration. It is local to the process in parallel computations
     * \return true on success
     * \note the semi-multipliers are updated by the projection onto the unit
     * ball of the augmented tangential semi-multipliers, which is the fixed
     * point of the augmented Lagrangian iteration, see the class
     * documentation
     */
    bool updateFrictionState(Context& ctx,
                             const mfem::Vector& u,
                             const mfem::Vector& forces,
                             const mfem::Vector& stiffnesses,
                             const real force_tolerance,
                             const real slip_tolerance,
                             bool& changed,
                             real& variation) noexcept override;
    /*!
     * \brief returns true if the frictionless contact is enforced by the
     * force-as-load splitting route of issue #594
     * \return `splitting_enforcement` and false when the contact involves
     * friction: the splitting route is the frictionless sibling of the
     * friction loop and they are not combined
     * \see ContactConstraintBase::isSplittingEnforced, setSplittingEnforcement
     */
    [[nodiscard]] bool isSplittingEnforced() const noexcept override;
    /*!
     * \brief disable the splitting route for the current resolution: the rows
     * of the constraint are exposed again and the contact is enforced by the
     * active-set method with the true tangent, see
     * ContactConstraintBase::disableSplittingEnforcement
     * \note this is the fallback of the splitting iteration when it stalls,
     * see `ConstrainedNewtonSolver` and issue #594. The rows are rebuilt with
     * the active set of the beginning of the time step, which the active-set
     * method then refines. This method allocates: it is not marked `noexcept`
     */
    void disableSplittingEnforcement() override;
    /*!
     * \brief select the force-as-load splitting route of issue #594 for this
     * frictionless contact
     * \param[in] splitting: true to carry the normal contact force as a dual
     * variable refreshed by a projected and accelerated update, false to
     * enforce the contact by exposed rows, as usual
     * \note the splitting route is the prototype of the constant-stiffness
     * contact splitting: no row of the constraint is exposed to the solver,
     * the normal contact force enters the primal solve as an explicit load
     * and the active-set loop is replaced by the dual iteration. It requires
     * a frictionless contact. The route runs in sequential and parallel
     * computations, the dual iteration being synchronized across the
     * processes; the constant-operator mode (the FrozenTangent parameter of
     * the constrained Newton solver) runs in parallel computations too, so
     * the parallel primal solves can use the frozen tangent, see
     * ConstrainedNewtonSolver. The acceleration of the dual update is the
     * Crossed-Secant algorithm, applied before the projection
     * \see isSplittingEnforced, issue #594
     */
    void setSplittingEnforcement(const bool splitting) noexcept {
      this->splitting_enforcement = splitting;
    }
    /*!
     * \brief get the normal contact forces of the splitting route
     * \return the dual variable of the splitting route, one entry per
     * candidate row, empty when the route is not active or not initialized
     * \note the forces are the physical nodal contact forces carried by the
     * dual variable, see `updateSplittingState`. They are the contact
     * reactions recovered by the splitting route, in place of the multipliers
     * of the exposed rows
     * \see updateSplittingState, issue #594
     */
    [[nodiscard]] const mfem::Vector& getContactForces() const noexcept {
      return this->row_contact_forces;
    }
    /*!
     * \brief initialize the normal contact force dual variable at the
     * beginning of a resolution, see ContactConstraintBase
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     * \note the dual variable is reset to zero and the acceleration history
     * is cleared: the splitting iteration starts from the structure without
     * contact force
     */
    bool initializeSplittingState(Context& ctx,
                                  const mfem::Vector& u0) noexcept override;
    /*!
     * \brief add the normal contact forces to the residual, see
     * ContactConstraintBase
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[out] residual: residual, to which the contact forces are added
     * \return true on success
     * \note the contact force of a candidate row is added along the contact
     * normal at the node, `P_i n_{r,i}`, and no tangent is added: the frozen
     * stiffness of the splitting route carries no penalty term
     */
    bool addSplittingContribution(Context& ctx, const mfem::Vector& u,
                                  mfem::Vector& residual) noexcept override;
    /*!
     * \brief update the normal contact force dual variable from the solution
     * of the last primal solve, see ContactConstraintBase
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last primal solve
     * \param[in] stiffnesses: diagonal of the jacobian of the problem, which
     * gives the augmentation of each node, see `computeNodeStiffnesses`
     * \param[in] force_tolerance: the forces smaller than this value are not
     * significant
     * \param[out] moved: true if the contact forces moved, so that the
     * splitting iteration must iterate again
     * \return true on success
     * \note the row geometry is refreshed at `u`, the dual update
     * `lambda <- Pi(lambda - rho g(u))` is run with the augmentation rho set
     * from the node stiffnesses, and the Crossed-Secant acceleration is
     * applied before the projection, see issue #594
     */
    bool updateSplittingState(Context& ctx, const mfem::Vector& u,
                              const mfem::Vector& stiffnesses,
                              const real force_tolerance,
                              bool& moved) noexcept override;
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
    /*!
     * \brief active sets already submitted to a resolution since the
     * beginning of the current one, with the stick/slip statuses of their nodes
     * (0: open, 1: stick or no friction, 2: slip): finding one of them again
     * means that the updates of the whole set cycle
     */
    std::vector<std::vector<char>> visited_active_sets;
    /*!
     * \brief if true, a single row is added or released per update: the row
     * with the largest penetration, or the row with the largest traction. This
     * is the rule of the active set method of R5.03.50, section 5.2.3, which
     * converges in a finite number of iterations for a linear problem. It
     * needs as many iterations as rows to change: it is only used once the
     * updates of the whole set have failed
     */
    bool single_row_updates = false;
    /*!
     * \brief states of the contact already submitted to a resolution since the
     * beginning of the current one, whose stick/slip statuses have been updated
     * (0: open, 1: stick, 2: slip, 3: slip in the direction opposite to the
     * first tangent vector, in two dimensions): finding one of them again means
     * that the updates of the statuses cycle, even if the active set does not
     * change
     */
    std::vector<std::vector<char>> visited_statuses;
    /*!
     * \brief if true, a single stick/slip status is changed per update: the one
     * which violates the Coulomb law the most, see `single_row_updates`
     */
    bool single_status_updates = false;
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
    //! \brief part of the slip of each slipping node which is opposite to its
    //! friction force direction and too small to be significant, see
    //! updateFrictionState
    std::vector<mfem::Vector> row_backward_slips;
    //! \brief value of `row_backward_slips` at the end of the last accepted
    //! time step. These slips are added to the ones of the next time step, see
    //! initializeFrictionState: else, a node which moves backward during a
    //! succession of small time steps would never stick
    std::vector<mfem::Vector> saved_row_backward_slips;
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
     * relative to the rigid body
     * \param[in] r: index of the candidate row
     * \param[in] u: current estimate of the solution
     * \return the slip of the node, tangential to the contact plane
     */
    [[nodiscard]] mfem::Vector computeSlip(int r, const mfem::Vector& u) const;
    /*!
     * \brief compute the direction of the friction load of a slipping node,
     * conjugate to the residual, i.e. the direction of its slip
     * \param[in] r: index of the candidate row
     * \param[in] u: current estimate of the solution
     * \param[out] tau: unit vector, tangential to the contact plane
     * \param[out] discarded: unit vector along the part of the slip which is
     * discarded, or zero
     * \return the norm of the augmented semi-multiplier; the direction is not
     * defined if it vanishes
     */
    [[nodiscard]] real computeSlipDirection(int r,
                                            const mfem::Vector& u,
                                            mfem::Vector& tau,
                                            mfem::Vector& discarded) const;
    /*!
     * \brief update the displacements of the rigid body at the nodes, see
     * row_body_displacements
     * \param[in] u: current estimate of the solution
     */
    void updateRowBodyDisplacements(const mfem::Vector& u);
    /*!
     * \return the index of the largest value if it is positive, -1 otherwise.
     * In parallel, a single process returns an index
     * \param[in] values: values associated with the candidate rows
     */
    [[nodiscard]] int selectSingleRow(
        const std::vector<real>& values) const noexcept;
    /*!
     * \return the rows to be added to the active set: all the penetrating
     * rows, or a single one once the updates of the whole set have been found
     * to cycle
     * \param[in] penetrations: penetration of the inactive rows, zero if the
     * row does not penetrate
     */
    [[nodiscard]] std::vector<int> selectPenetratingRows(
        const std::vector<real>& penetrations);
    /*!
     * \brief select the stick/slip statuses to be changed: all the ones which
     * violate the Coulomb law, or a single one once the updates of all of them
     * have been found to cycle
     * \param[in,out] violations: violation of the Coulomb law by the status of
     * each candidate row, as a force, zero if the status is right. The ones of
     * the statuses which are not to be changed are set to zero
     * \param[in] directions: directions of the friction forces of the nodes
     * which start to slip
     */
    void selectStatusUpdates(std::vector<real>& violations,
                             const std::vector<mfem::Vector>& directions);
    /*!
     * \brief set the stick/slip status of a node which enters the contact
     * \param[in] r: index of the candidate row
     * \param[in] u: current estimate of the solution
     * \param[in] slip_tolerance: the slips smaller than this value are not
     * significant
     */
    void initializeRowStatus(const int r,
                             const mfem::Vector& u,
                             const real slip_tolerance);
    //! \brief name of the friction model, the empty string when the contact
    //! is frictionless
    std::string friction_model;
    //! \brief friction coefficient of the Coulomb model, zero when the contact
    //! is frictionless
    real friction_coefficient = 0.0;
    //! \brief name of the friction resolution method selected by the Method
    //! parameter of the friction model, `"AugmentedLagrangian"` by default
    std::string friction_method = "AugmentedLagrangian";
    //! \brief fixed-point acceleration of the outer Uzawa iteration resolving
    //! the lagged semi-multipliers of the augmented Lagrangian friction
    //! method, created by parseFrictionModel when an acceleration is selected:
    //! `UAnderson` by default, null when no acceleration is selected
    std::unique_ptr<AccelerationAlgorithm> acceleration;
    //! \brief name of the fixed-point acceleration of the outer iteration of
    //! the augmented Lagrangian friction method, selected by the Acceleration
    //! parameter of the Coulomb friction model, `UAnderson` by default
    std::string friction_acceleration = "UAnderson";
    //! \brief number of iterates recorded by the acceleration of the augmented
    //! Lagrangian friction method: it drives its trigger and is reset at
    //! the beginning of each resolution, see initializeFrictionState
    size_type al_outer_iteration = 0;
    //! \brief change of the semi-multipliers under which they are no longer
    //! extrapolated, selected by the UzawaTolerance parameter of the Coulomb
    //! friction model, 1e-9 by default
    real uzawa_tolerance = 1e-9;
    //! \brief displacement of the boundary node associated with each candidate
    //! row at the beginning of the time step, set by `initializeFrictionState`
    std::vector<mfem::Vector> row_reference_displacements;
    //! \brief displacement during the time step of the material point of the
    //! rigid body located at each node, see updateRowBodyDisplacements
    std::vector<mfem::Vector> row_body_displacements;
    //! \brief largest change of `row_body_displacements` at the nodes in
    //! contact during its last update
    real body_displacement_change = real{};
    //! \brief augmentation parameter of the friction law of each candidate row
    //! during the next internal solve: ratio of the stiffness of the node and
    //! of twice its Coulomb bound, see updateFrictionState. A null value
    //! freezes the direction of the friction force
    std::vector<real> row_augmentations;
    //! \brief factor applied to `row_augmentations`, see updateFrictionState
    real augmentation_factor = real{1};
    //! \brief rows released during the current resolution, see
    //! initializeRowStatus
    std::vector<char> released_rows;
    //! \brief true if a stick/slip status has changed since the last call to
    //! rebuildExposedData
    bool are_exposed_data_outdated = false;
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
    //! \brief true if the frictionless contact is enforced by the
    //! force-as-load splitting route of issue #594, selected by
    //! `setSplittingEnforcement`: no row is exposed to the solver and the
    //! normal contact force is carried by `row_contact_forces`
    bool splitting_enforcement = false;
    //! \brief true if the splitting route has been disabled for the current
    //! resolution because its iteration stalled: the rows are exposed again
    //! and the contact is enforced by the active-set method, see
    //! `disableSplittingEnforcement`. It is lifted at the beginning of the
    //! next time step, see `updateConstraintValue`
    bool splitting_disabled = false;
    //! \brief normal contact force of each candidate row, i.e. the dual
    //! variable of the splitting route, in physical units: it is refreshed by
    //! the projected and accelerated update `updateSplittingState` and enters
    //! the primal solve as an explicit load, see `addSplittingContribution`.
    //! It is sized as the number of candidate rows and reset to zero at the
    //! beginning of each resolution, see `initializeSplittingState`
    mfem::Vector row_contact_forces;
    //! \brief fixed-point acceleration of the dual update of the splitting
    //! route, the Crossed-Secant algorithm applied before the projection,
    //! created by `initializeSplittingState`, null when the route is inactive
    std::unique_ptr<AccelerationAlgorithm> splitting_acceleration;
    //! \brief number of dual updates carried out since the beginning of the
    //! current resolution: it drives the trigger of the acceleration and is
    //! reset by `initializeSplittingState`
    size_type splitting_iteration = 0;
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
    //! \brief for each candidate row, bit `k` is set if the `k`-th tangential
    //! row is withheld because it only acts on essential degrees of freedom,
    //! e.g. for a node of a symmetry plane, see getExposedTangentRow
    std::vector<char> withheld_tangents;
    /*!
     * \brief compute the stiffness of the node associated with each candidate
     * row, i.e. the largest diagonal term of its free degrees of freedom
     * \param[in] diagonal: diagonal of the jacobian of the problem
     * \return the stiffnesses, which are positive. The largest stiffness of the
     * contact is used for the nodes whose displacement is imposed
     * \note this call is collective in parallel computations
     */
    [[nodiscard]] std::vector<real> computeNodeStiffnesses(
        const mfem::Vector& diagonal) const;
    /*!
     * \return the exposed row of a tangential direction of a node, or -1
     * \param[in] r: index of the candidate row
     * \param[in] k: index of the direction in the tangent basis
     */
    [[nodiscard]] int getExposedTangentRow(const int r,
                                           const int k) const noexcept;
    //! \brief the essential degrees of freedom of the problem, set by
    //! notifyEssentialContactDofs at the beginning of each enforcement build:
    //! the exposed rows acting only on these degrees of freedom are withheld,
    //! see the method
    std::vector<size_type> contact_essential_dofs;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX */
