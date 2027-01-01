/*!
 * \file   include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx
 * \brief  This file declares the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX

#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/InteriorPointFriction.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem {
  // forward declaration: the linear solver is passed by reference
  class Solver;
  // forward declarations: the reference data of a mortar contact element is
  // built from the boundary element transformation and trace finite element
  class ElementTransformation;
  class FiniteElement;
}  // namespace mfem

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
   * and at the corners, see MeshRigidBody2D and MeshRigidBody3D. The body
   * provides, for a point `x` of the global frame and a time `t`, the signed
   * distance `d(x, t)` to its outer surface, positive as long as `x` does not
   * penetrate the body, and the outward unit normal `n(x, t)` of the outer
   * surface.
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
   * The contact can be discretized by a mortar method instead of the
   * node-to-segment collocation described above, with the `Discretization`
   * parameter or the `setDiscretization` method: the no-penetration
   * condition is then enforced weakly, the gap being integrated over the
   * boundary elements of the contacted boundary against piecewise smooth
   * dual Lagrange multiplier shape functions, which yields smooth contact
   * pressures and passes the contact patch tests, see issue #553. The
   * multiplier of a contact node is no longer the nodal contact force
   * divided by the boundary element scale of the node: it is the weight
   * conjugate to the integrated row, the force carried by a node being
   * `lambda_i w_i`, `w_i` the nodal weight of the dual basis, the sum of the
   * integrals of the primal shape functions of the node over the contact
   * elements. The dual basis is built element-wise from the biorthogonality
   * condition `int Phi_i N_j = delta_ij int N_j`, as described in
   * Popp, Wohlmuth, Gee and Wall, "Dual quadratic mortar finite element
   * methods for 3D finite deformation contact", SIAM J. Sci. Comput., 2012,
   * and in the dual mortar report of the bibliography. Friction is resolved
   * by the augmented Lagrangian and the interior point friction methods: the
   * Coulomb bound reads the normal force carried by the node. The tangential
   * rows are integrated over the contact elements containing the node, like
   * the normal rows, see computeMortarTangentRows: they are the weak
   * tangential condition of the mortar discretization, exact when the
   * contact normal is constant over the contact elements, i.e. identical to
   * the node-based tangential rows of the node-to-segment discretization for
   * the linear elements. The friction law is validated on contact patches
   * whose normal is locally constant, e.g. a flat punch, and on curved
   * contact patches in sequential computations: a tangential direction
   * acting (nearly) wholly on the essential degrees of freedom, e.g. the
   * tangential direction of a node of a symmetry plane whose tangent lies
   * along the cut, is withheld, its friction force being the reaction of
   * the boundary condition, and the folded remnants of such rows are not
   * exposed, since they would be numerically degenerate constraint rows,
   * see rebuildExposedData and issue #553. In parallel computations, the
   * friction law is not run on curved contact patches: the friction state
   * reads the multipliers of the processor-local rows, and the normal rows
   * with remote columns on a curved patch are global rows. The reduced
   * SOCCP of the `InteriorPointContact` method, which models a gap
   * collocated at each node, is rejected with the mortar discretization.
   * The mortar discretization is available in parallel computations as
   * well, restricted there to the finite strain hypothesis: the rows
   * whose columns span several processes are emitted as global rows, see
   * AbstractConstraint::getGlobalRows, which are supported only by the
   * Lagrange multiplier strategy, see ConstraintEnforcement::build and
   * issue #572. Both enforcement strategies are validated in parallel
   * computations on contact patches whose normal is locally constant: the
   * biorthogonality condition collapses the normal and the tangential rows
   * to the degrees of freedom of their own node, so that the rows of a flat
   * contact patch remain processor-local, see rebuildExposedData. The
   * Coulomb friction law is supported in parallel computations: the
   * reference state of the contact nodes is gathered across the processes,
   * see issue #640.
   *
   * \warning the mortar rows act on the degrees of freedom of all the nodes
   * of the contact elements containing the node of the row: a contact
   * boundary which meets a boundary handled by Dirichlet boundary conditions
   * makes the rows act partially on essential degrees of freedom. The rows
   * are then folded: the columns acting on the essential degrees of freedom,
   * whose displacements are imposed, are removed from the exposed rows and
   * their action at the current estimate of the unknowns is subtracted from
   * the right-hand side of the exposed rows, the contact force on an
   * essential degree of freedom being the boundary reaction, see
   * `notifyEssentialContactDofs`. A row acting wholly on them is withheld,
   * as for the node-to-segment rows. The coupled rows also require the
   * blocks of the exposed rows to be the connected components of the active
   * rows sharing a contact element, which the mortar discretization builds,
   * see `rebuildExposedData`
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
   * \note the interior point resolution of the contact-friction problem
   * withholds the candidate nodes whose clearance at the current estimate
   * exceeds a generous multiple (ten) of the characteristic length of the
   * contacted boundary: the second-order cone complementarity problem of
   * the paper models declared near-contact points. The withheld nodes carry
   * no contact load. The clearances are evaluated again at each Newton
   * iteration, and an estimate at which a node penetrates the body is not
   * accepted, see `resolveInteriorPointContact` and the clearance cutoff
   * member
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
     * \note the mortar contact elements are built here, from the reference
     * geometry, whatever the contact discretization: they are used by the
     * mortar discretization selected with `setDiscretization`, see issue
     * #553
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
     * `AugmentedLagrangian` by default: the augmented Lagrangian friction
     * law, whose augmentation parameter is deduced from the stiffness of the
     * contacted nodes and of their Coulomb bound, see `updateFrictionState`,
     * `InteriorPoint`, the interior point resolution of the Coulomb
     * friction law (issue #599): the
     * friction forces are the unknowns of the extended coupled system of
     * the Lagrange multipliers route, resolved by the log-barrier
     * homotopy of the ball section of the cone, its schedule being tuned by
     * the optional `InteriorPointTheta`, `InteriorPointKappa`,
     * `InteriorPointFloor`, `InteriorPointMargin` and
     * `InteriorPointBarrierStiffness` keys, or `InteriorPointContact`, the
     * interior point resolution of the contact and of the friction together.
     * The Elimination strategy is rejected with an explicit message, when the
     * problem is solved, under both interior point methods. Any other form
     * is rejected when the constraint is created. The contact is frictionless
     * when the parameter is absent
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * - `Discretization` (optional): the contact discretization,
     * `NodeToSegment` by default or `Mortar`, see the class documentation and
     * `setDiscretization`. The mortar discretization is rejected with the
     * `InteriorPointContact` friction resolution method and is restricted in
     * parallel computations, see `setDiscretization`
     * \warning an exception is thrown if the `Body` parameter is missing, if
     * it is neither a dictionary nor a string, if the rigid body cannot be
     * built or found in the mesh discretization, if its spatial dimension
     * differs from the spatial dimension of the mesh, if no boundary is
     * selected, if the `FrictionModel` parameter is invalid, or if the
     * discretization parameters are inconsistent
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
    [[nodiscard]] bool defineRigidBody(
        Context& ctx, std::unique_ptr<AbstractRigidBody2D> b) noexcept;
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
    [[nodiscard]] bool defineRigidBody(
        Context& ctx, std::unique_ptr<AbstractRigidBody3D> b) noexcept;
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
     * \brief set the contact discretization
     * \param[in] d: the discretization, `NodeToSegment` (the default) or
     * `Mortar`, the value of the `Discretization` parameter of the constructor
     * taking the parameters of the constraint
     * \note this method shall be called before the rigid body is defined and
     * before the constraint is added to the problem
     * \warning an exception is thrown if `d` is neither `NodeToSegment` nor
     * `Mortar`, if the rigid body has already been defined, the candidate
     * rows being built with it, or if the friction resolution method is
     * `InteriorPointContact`, the reduced SOCCP of which models a gap
     * collocated at each node, see issue #553
     * \note in parallel computations, the mortar discretization is restricted
     * to the finite strain hypothesis: building the candidate rows fails
     * otherwise, see issue #553. The friction law is not run on curved
     * contact patches in parallel computations, see the class documentation,
     * and the rows whose columns span several processes are supported only
     * by the Lagrange multiplier strategy, see issue #641
     * \see getDiscretization
     */
    void setDiscretization(const std::string& d);
    /*!
     * \brief get the contact discretization
     * \return `NodeToSegment` (the default) or `Mortar`, see
     * `setDiscretization`
     */
    [[nodiscard]] const std::string& getDiscretization() const noexcept {
      return this->discretization;
    }
    /*!
     * \brief returns true if the contact is discretized by the mortar method
     * \return true if `getDiscretization` returns `Mortar`
     */
    [[nodiscard]] bool isMortar() const noexcept {
      return this->discretization == mortar_discretization_name;
    }
    /*!
     * \brief scale of each candidate row, in the order of the candidate rows
     * \return the scales: under the node-to-segment discretization, the norm
     * of the boundary normal row of the node, i.e. the boundary element scale
     * `h_i`; under the mortar discretization, the nodal weight `w_i` of the
     * dual basis, the sum of the integrals of the primal shape functions of
     * the node over the contact elements, see `buildMortarContactElements`
     * \note the normal contact force carried by the node of a candidate row
     * is the product of its multiplier by this scale, for a contact normal
     * which is locally constant: the multiplier conjugate to an exposed row
     * is the force recovered by
     * `ConstrainedNewtonSolver::getLagrangeMultipliers`, divided by the norm of
     * the exposed row, which is this scale under the node-to-segment
     * discretization and the norm of the integrated row under the mortar
     * discretization
     * \see computeContactReaction
     */
    [[nodiscard]] const std::vector<real>& getRowScales() const noexcept {
      return this->row_scales;
    }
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
    /*!
     * \return the global rows of the mortar discretization in parallel
     * computations, or a null optional reference: a mortar row whose columns
     * span several processes cannot be processor-local, see
     * AbstractConstraint::getGlobalRows. The rows are emitted on the process
     * owning their node and their columns are numbered in the global true
     * degrees of freedom. In sequential computations and under the
     * node-to-segment discretization, no global row is emitted
     * \see getGlobalRowsRHS
     */
    OptionalReference<const mfem::SparseMatrix> getGlobalRows()
        const noexcept override;
    /*!
     * \return the right-hand side of the global rows, see getGlobalRows
     */
    const mfem::Vector& getGlobalRowsRHS() const noexcept override;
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
        Context& ctx,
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
     * flat bodies. The linearization is incomplete (quasi-Newton) if the
     * curvature is not available, see AbstractRigidBody2D::distanceHessian.
     * This term is only assembled for the constraints enforced by Lagrange
     * multipliers
     */
    void accumulateCurvatureHessian(
        mfem::SparseMatrix& hessian,
        const mfem::Vector& row_multipliers,
        const mfem::Vector& u) const noexcept override;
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
     * tangential rows after its normal row, see rebuildExposedData. In
     * parallel computations of the mortar discretization, a tangential row
     * whose columns span several processes is emitted as a global row, which
     * has no processor-local index: the tangential rows of a node are no
     * longer contiguous then, see exposed_tangent_row_ids, getExposedTangentRow
     * and issue #640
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
    void accumulateFrictionCoupling(
        mfem::SparseMatrix& coupling,
        const mfem::Vector& row_multipliers,
        const mfem::Vector& u) const noexcept override;
    /*!
     * \brief store the essential degrees of freedom and rebuild the exposed
     * data, see ContactConstraintBase::notifyEssentialContactDofs
     * \note a candidate row whose acting columns are all essential is
     * withheld from the exposed rows: it is wholly determined by the
     * Dirichlet boundary conditions and the enforcement rejects multiplier
     * rows acting on them. A row acting partially on them is folded: its
     * essential columns are removed from the exposed row and their action at
     * the last estimate of the unknowns is subtracted from its right-hand
     * side, the contact force on an essential degree of freedom being the
     * boundary reaction, see rebuildExposedData. A node whose slip is
     * prescribed has then no tangential row in the withheld direction: its
     * friction force is the boundary reaction, stripped from the essential
     * degrees of freedom of the residual, see
     * ConstrainedNewtonSolver::computeResidual. The tangential rows of a
     * node are exposed all-or-nothing: the consumers read them as a
     * contiguous family of `mesh_dimension - 1` rows
     */
    void notifyEssentialContactDofs(
        const std::vector<size_type>& dofs) noexcept override;
    /*!
     * \brief returns true when the friction model selects the interior
     * point resolution of the Coulomb friction law
     * \return true when the `Method` parameter of the friction model is
     * `InteriorPoint`, false otherwise
     * \see InteriorPointFriction
     */
    [[nodiscard]] bool hasInteriorPointFriction() const noexcept override;
    /*!
     * \brief the contact-friction problem is resolved by the reduced
     * second-order cone complementarity problem (scope 2)
     * \return true when the `Method` parameter of the friction model is
     * `InteriorPointContact`, false otherwise
     * \note the contact membership and the friction state emerge from the
     * path following: no row of the constraint is exposed to the
     * enforcement, and the contact action enters the residual as the
     * resolved loads, see
     * ContactConstraintBase::hasInteriorPointContactResolution
     */
    [[nodiscard]] bool hasInteriorPointContactResolution()
        const noexcept override;
    /*!
     * \brief resolve the contact-friction problem at a Newton iterate by
     * an interior point method: gather the candidate rows, follow the path and
     * store the resolved forces
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] ls: linear solver for the free structural tangent, only used
     * without candidate node, or in parallel computations without `MUMPS`
     * \param[in] A: the free structural tangent (the reduced jacobian
     * without the friction tangent and without the rows of this constraint),
     * primary space
     * \param[in] res_primary: the structural residual without the contact
     * loads, primary space
     * \param[in] primary_dofs: primary degrees of freedom of the problem
     * \param[in] tol: tolerance of the stopping test of the driver
     * \param[out] result: the resolution result, carrying the displacement
     * correction (primary space) and the resolved reactions
     * \return true on success
     * \note the essential degrees of freedom do not appear in the rows of the
     * linearized problem. The nodes whose normal displacement is wholly
     * imposed are withheld: their contact force is the boundary reaction
     * \note the candidate nodes whose clearance at the current estimate
     * exceeds the clearance cutoff are withheld from the second-order cone
     * complementarity problem, see the clearance cutoff member
     * \see InteriorPointContactResolution
     */
    [[nodiscard]] bool resolveInteriorPointContact(
        Context& ctx,
        const mfem::Vector& u,
        mfem::Solver& ls,
        const mfem::Operator& A,
        const mfem::Vector& res_primary,
        const std::vector<int>& primary_dofs,
        const real tol,
        InteriorPointContactResolution::Result& result) noexcept override;
    [[nodiscard]] bool areInteriorPointContactLawsSatisfied(
        const mfem::Vector& u,
        const real largest_displacement) const noexcept override;
    [[nodiscard]] bool actOnContactCandidates(
        const mfem::SparseMatrix& rows) const noexcept override;
    /*!
     * \brief the contact forces resolved by the reduced SOCCP at the last
     * Newton iterate of the resolution
     * \param[out] P: normal forces (the compression, physical units), one
     * per candidate row; empty when the resolution did not run
     * \param[out] T: friction forces, `n (mesh_dimension - 1)` entries, in
     * the tangent basis of the rows
     * \return true when a resolved state is available
     */
    [[nodiscard]] bool getInteriorPointContactForces(
        mfem::Vector& P, mfem::Vector& T) const noexcept;
    /*!
     * \brief collect the interior point friction unknowns of the constraint
     * \param[out] active_rows: the candidate row of each friction unknown
     * block, in the extension order: the active candidate rows carrying a
     * positive cone radius, ordered by candidate row
     * \param[out] n_t: the tangential dimension, `mesh_dimension - 1`
     * \return true on success
     * \see ContactConstraintBase::collectInteriorPointFrictionState
     */
    bool collectInteriorPointFrictionState(
        std::vector<int>& active_rows,
        std::size_t& n_t) const noexcept override;
    /*!
     * \brief build the interior point friction system of the constraint
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[out] rows: the slip rows, sized by the caller:
     * `n_active n_t x mesh_dimension`
     * \param[out] loads: the friction loads, sized by the caller:
     * `mesh_dimension x n_active n_t`
     * \param[out] hessian: the barrier Hessian, sized by the caller:
     * `n_active n_t x n_active n_t`
     * \param[out] rhs: the barrier equations, sized by the caller:
     * `n_rows n_t` entries, one block per candidate row
     * \return true on success
     * \see ContactConstraintBase::buildInteriorPointFrictionSystem
     */
    [[nodiscard]] bool buildInteriorPointFrictionSystem(
        Context& ctx,
        const mfem::Vector& u,
        mfem::SparseMatrix& rows,
        mfem::SparseMatrix& loads,
        mfem::SparseMatrix& hessian,
        mfem::Vector& rhs) const noexcept override;
    /*!
     * \brief apply the friction force corrections of the coupled system
     * \param[in] active_rows: the candidate row of each friction unknown
     * block, as collected by `collectInteriorPointFrictionState`
     * \param[in] n_t: the tangential dimension
     * \param[in] corrections: the corrections of the coupled solution,
     * `n_t` entries per active candidate row, in the same order
     * \see ContactConstraintBase::addInteriorPointFrictionCorrections
     */
    void addInteriorPointFrictionCorrections(
        const std::vector<int>& active_rows,
        const std::size_t n_t,
        const real* corrections) const noexcept override;
    /*!
     * \brief the interior point resolution component of the constraint
     * \return the component carrying the barrier parameter, the schedule
     * state and the cone radii, nullptr when the friction model does not
     * select the interior point resolution
     * \see ContactConstraintBase::interiorPointFriction
     */
    [[nodiscard]] InteriorPointFriction* interiorPointFriction()
        const noexcept override;
    /*!
     * \brief assemble the rescaled contact rows of the interior point
     * contact resolution (issue #599, phase 2)
     *
     * For each candidate node, the normal row and the tangential rows (the
     * orthonormal tangent basis of the contact plane, scaled by the friction
     * coefficient), placed at the degrees of freedom of the node: this is
     * the rescaled row matrix `B_t` (normal rows unscaled, tangential rows
     * scaled by mu). The normal row carries the unit contact normal
     * reversed, the normal pointing from the rigid body into the structure:
     * in the kinematic equation of the paper (`M v + f = H^T r`, `r` in the
     * Coulomb cone, its normal component the compression), the contact
     * action of the body on the structure is `H^T r`, hence the normal row
     * of `H` is the normal which pushes the node away from the body, the
     * opposite of the contact normal `n_r,i` of the constraint (pointing
     * from the structure into the body). The gap-driven kinematic term
     * `w_t` is the construction of RR-7727 (Acary & Cadoux, equation (28):
     * `w = b(t_{k+1}) - (I - e_k e_k^T) g_k`, the modified incremental gap)
     * transcribed to the displacement-level incremental problem of the
     * library: the normal block carries the gap at the current estimate (the
     * rigid body bias, the normal part of the previous gap being projected
     * out by the tangent plane projection), the tangential block mu times
     * the slip at the current estimate (the previous gap projected on the
     * tangent plane is the stick reference of the slip, which the library
     * encodes by measuring the slip from the beginning of the time step,
     * `initializeFrictionState`): the kinematic equation `B_t du + w_t +
     * E s = wt` then reproduces the linearized clearance `g_i - n.du` and
     * slip `sigma_i + t.du` at the corrected displacement. The method is
     * static so that the assembly is validated on synthetic geometry,
     * without a discretization.
     * \param[in, out] ctx: execution context
     * \param[in] d: cone dimension, mesh_dimension
     * \param[in] mu: friction coefficient
     * \param[in] normals: unit contact normal of each candidate node,
     * pointing from the structure into the rigid body: zero nodes are valid,
     * a parallel process owning no local contact row builds empty rows
     * \param[in] node_dofs: degrees of freedom of each candidate node,
     * ordered by component
     * \param[in, out] B_t: the rescaled contact rows, `(n d) x N`,
     * accumulated by the method
     * \param[in] gaps: gap of each candidate node at the current estimate
     * \param[in] slips: slip of each candidate node, the tangential
     * displacement since the beginning of the time step in the physical
     * space (`computeSlip`)
     * \param[out] w_t: the gap-driven kinematic term, `n d` entries
     * \return true on success
     * \see InteriorPointContact
     */
    [[nodiscard]] static bool buildInteriorPointContactRows(
        Context& ctx,
        const int d,
        const real mu,
        const std::vector<mfem::Vector>& normals,
        const std::vector<std::vector<int>>& node_dofs,
        mfem::SparseMatrix& B_t,
        const std::vector<real>& gaps,
        const std::vector<mfem::Vector>& slips,
        mfem::Vector& w_t);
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
     * \brief a contact element of the mortar discretization
     *
     * The mortar discretization integrates the contact constraints over the
     * boundary elements of the contacted boundary, the slave surface, instead
     * of collocation at the boundary nodes: each boundary element carries the
     * local data of the dual mortar formulation, see the class documentation
     * and issue #553. The element-local primal mass matrix `M_e` and the
     * diagonal matrix `D_e` of the integrals of the primal shape functions
     * give the element-local dual basis transformation `A_e = D_e M_e^{-1}`,
     * which realizes the biorthogonality condition
     * `int Phi_i N_j = delta_ij int N_j` on the element: the dual shape
     * functions `Phi_i = sum_k A_ik N_k` are discontinuous across the
     * elements and each node of the contact boundary carries one multiplier,
     * as in the node-to-segment discretization. The data are fixed by the
     * reference geometry: the dual basis and the quadrature are built once,
     * in the reference configuration, and the normal and the gap of the
     * quadrature points are refreshed by the constraint under the finite
     * strain hypothesis, like the node-to-segment normals
     */
    struct MortarContactElement {
      //! \brief index of the boundary element in the mesh
      int bdr_index;
      //! \brief orientation factor `sigma_e` of the element: the normal of
      //! the rigid body outer surface at the quadrature points is oriented
      //! as `sigma_e n / |n|`, with the same convention as the orientation
      //! factors of the node-to-segment rows, see `buildCandidateRows`
      real sigma;
      //! \brief true degrees of freedom of the element nodes, ordered by
      //! node then by component. In parallel computations they are numbered
      //! in the global true degree of freedom numbering, the prefix sum of
      //! the local true sizes in process order: a degree of freedom owned by
      //! the process is local to it, the others are remote, see
      //! syncMortarRemoteData. In sequential computations the global and the
      //! local numberings are merged
      std::vector<std::vector<int>> dofs;
      //! \brief candidate rows of the element nodes, in the node order: one
      //! multiplier per node, as in the node-to-segment discretization
      std::vector<int> rows;
      //! \brief reference positions of the quadrature points
      std::vector<mfem::Vector> quadrature_points;
      //! \brief quadrature weights: the rule weights times the Jacobian
      //! determinants of the boundary element transformation at the
      //! quadrature points, i.e. the reference surface measures
      std::vector<real> quadrature_weights;
      //! \brief values of the primal shape functions at the quadrature
      //! points, `shape(q n_e + j) = N_j(xi_q)`, ordered by quadrature point
      //! then by node
      std::vector<real> shape;
      //! \brief element-local dual basis transformation `A_e`,
      //! `transformation(i n_e + k) = A_ik`, row-major
      std::vector<real> transformation;
      //! \brief values of the dual shape functions at the quadrature
      //! points, `dual_shape(i n_q + q) = Phi_i(xi_q) = sum_k A_ik
      //! N_k(xi_q)`: they are fixed by the reference geometry, as the
      //! transformation
      std::vector<real> dual_shape;
      //! \brief integrals of the primal shape functions over the element,
      //! `shape_integrals(j) = int_e N_j dA`: they give the diagonal of
      //! `D_e` and the nodal weights of the dual basis
      std::vector<real> shape_integrals;
      //! \brief normals of the rigid body outer surface at the quadrature
      //! points, oriented as `sigma_e n / |n|`: they are refreshed at the
      //! deformed position of the quadrature points under the finite strain
      //! hypothesis, the previous values being kept where the normal of the
      //! body is undefined, as for the node-to-segment normals
      std::vector<mfem::Vector> quadrature_normals;
    };
    /*!
     * \brief the tangential rows of a sticking node of the mortar
     * discretization
     *
     * The tangential rows of the mortar discretization are integrated over
     * the contact elements containing the node, like the normal rows: the row
     * of the tangent direction `kappa` of the node `i` reads
     * `int Gamma Phi_i t_kappa . u_h dA`, `t_kappa` being the tangent basis
     * of the contact plane at the quadrature points, built from the oriented
     * normal of the rigid body outer surface there. The row enforces the
     * vanishing of the weighted slip since the beginning of the time step for
     * the node which sticks: it is the weak tangential condition of the
     * mortar discretization, exact for a contact normal which is constant
     * over the contact elements, i.e. identical to the node-based tangential
     * rows of the node-to-segment discretization for the linear elements.
     * The columns acting on the essential degrees of freedom are folded into
     * the right-hand side, as for the normal rows, see `rebuildExposedData`
     */
    struct MortarTangentRow {
      //! \brief entries of the row on the free degrees of freedom, ordered by
      //! column: `entries[j].first` is the column and `entries[j].second` the
      //! entry. The row is withheld when it is empty: it acts wholly on the
      //! essential degrees of freedom, whose displacement is imposed
      std::vector<std::pair<int, real>> entries;
      //! \brief right-hand side of the row: the weighted tangential
      //! displacement at the beginning of the time step. In sequential
      //! computations it is folded: the action of the row on the essential
      //! degrees of freedom at the last estimate of the unknowns is
      //! subtracted. In parallel computations the folding is achieved by
      //! rebuildExposedData, which owns the gathered essential degrees of
      //! freedom, see issue #640
      real rhs = 0.0;
      //! \brief magnitude of the row before the folding of the essential
      //! columns: the largest absolute entry over all the columns, including
      //! the essential ones. It measures the strength of the row, and the
      //! folded row is compared to it to detect the tangential directions
      //! which act (nearly) wholly on the essential degrees of freedom, see
      //! rebuildExposedData and issue #553
      real scale = 0.0;
    };
    /*!
     * \brief resolve the reduced SOCCP of the interior point contact resolution
     * under the mortar discretization (issue #637)
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \param[in] ls: linear solver for the structural tangent
     * \param[in] A: the free structural tangent at the current iterate
     * \param[in] res_primary: the structural residual without the contact
     * loads, primary space
     * \param[in] primary_dofs: primary degrees of freedom of the problem
     * \param[in] tol: tolerance of the stopping test of the driver
     * \param[out] result: the resolution result
     * \return true on success
     * \note this is the mortar counterpart of `resolveInteriorPointContact`:
     * the normal block of the kinematic equation reads the action of the
     * mortar rows, which is the weighted gap int Phi_i g_n dA at the current
     * estimate, and the tangential blocks read the slip weighted against the
     * dual shape functions, int Phi_i s dA. The normal force conjugate to
     * the weighted gap is the nodal force lambda_i w_i. The essential columns
     * of the rows are dropped: the displacement of the essential degrees of
     * freedom is imposed. The method is restricted to sequential computations:
     * the mortar rows of a parallel computation act on degrees of freedom
     * owned by the other processes, which the per-process SOCCP does not
     * carry, see issue #637
     * \see resolveInteriorPointContact
     */
    [[nodiscard]] bool resolveInteriorPointContactMortar(
        Context& ctx,
        const mfem::Vector& u,
        mfem::Solver& ls,
        const mfem::Operator& A,
        const mfem::Vector& res_primary,
        const std::vector<int>& primary_dofs,
        const real tol,
        InteriorPointContactResolution::Result& result) noexcept;
    /*!
     * \brief compute the integrated tangential rows of the sticking active
     * candidate rows of the mortar discretization
     * \param[out] rows_out: per candidate row, per tangent direction: the
     * integrated row. The rows of the nodes which are not active or which do
     * not stick are left empty
     * \param[in] all_candidate_rows: compute the rows of all the candidate
     * rows instead of the active sticking ones only. The interior point
     * contact resolution (#637) resolves the contact membership by the path
     * following of the reduced SOCCP: the active set and the stick states are
     * inert, and the tangential rows of the candidate rows retained by the
     * clearance cutoff are needed
     * \note this method is called by `rebuildExposedData` under the mortar
     * discretization and the augmented Lagrangian friction: the directions
     * whose row is empty are withheld, see `withheld_tangents`. It allocates:
     * an allocation failure is reported by the `catch (...)` handlers of the
     * callers instead of terminating the process
     */
    bool computeMortarTangentRows(
        std::vector<std::vector<MortarTangentRow>>& rows_out,
        const bool all_candidate_rows = false) const;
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
     * \brief build the candidate rows of the mortar discretization
     * \param[in, out] ctx: execution context
     * \param[in] orient_normals: if true, the normal of the rigid body is
     * oriented with the normal of the elastic boundary. If false, the normal
     * of the rigid body is known to be outward
     * \return true on success, false on failure
     * \note the mortar contact elements are built once, on the first call,
     * from the reference geometry: the quadrature, the dual basis
     * transformations, the nodal weights and the integral positivity checks
     * are geometry-only. The orientation factors of the elements and the
     * rows are rebuilt at each call, like in `buildCandidateRows`
     * \warning it fails and a message is registered in the context if the
     * normal of the rigid body vanishes or if it is orthogonal to the
     * boundary normal at one of the contact elements while being oriented,
     * if the dual basis has a non positive integral or if a nodal weight
     * vanishes, the mortar formulation requiring positive dual shape
     * function integrals and positive nodal weights, see the class
     * documentation and issue #553
     */
    bool buildCandidateRowsMortar(Context& ctx, const bool orient_normals);
    /*!
     * \brief build the mortar contact elements from the reference geometry
     * \param[in] fed: finite element discretization, sequential
     * \param[in] boundary_attributes: identifiers of the contacted
     * boundaries
     * \throws std::runtime_error if a boundary element of a contacted
     * boundary has an unsupported geometry, if its trace finite element is
     * not scalar, if the element-local primal mass matrix is singular or if
     * a node of a contact element is not a candidate row: the mortar
     * contact elements are built by the constructor, whatever the contact
     * discretization, so that `setDiscretization` can switch to the mortar
     * discretization at any time before the rigid body is defined, see issue
     * #553
     * \note in parallel computations the contact elements are the boundary
     * elements owned by the process: the degrees of freedom of their nodes
     * are numbered in the global true degree of freedom numbering and a node
     * owned by another process is not a candidate row here, the contribution
     * of the element to its row being sent to the owning process, see
     * buildMortarContactElementsParallel and
     * exchangeMortarRemoteContributions
     * \note the quadrature integrates the polynomials of the element-local
     * mass matrices exactly and the non polynomial gap integrands to the
     * order of the dual basis. The integral positivity of the dual shape
     * functions and the positivity of the nodal weights are checked by
     * `buildCandidateRowsMortar`, which is only called by the mortar
     * discretization: a node-to-segment contact on a higher-order boundary
     * shall not be rejected by a mortar-only check
     */
    void buildMortarContactElements(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes);
    /*!
     * \brief build the mortar contact elements in sequential computations,
     * see buildMortarContactElements
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the contacted
     * boundaries
     */
    void buildMortarContactElementsSequential(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes);
    /*!
     * \brief build the mortar contact elements in parallel computations, see
     * buildMortarContactElements
     * \param[in] fed: finite element discretization, parallel
     * \param[in] boundary_attributes: identifiers of the contacted
     * boundaries
     * \note the contact elements are the boundary elements owned by the
     * process. The degrees of freedom of their nodes are numbered in the
     * global true degree of freedom numbering, the prefix sum of the local
     * true sizes in process order, gathered here: a node owned by another
     * process is not a candidate row, and the contributions of the elements
     * to the rows of these nodes are planned here, see
     * exchangeMortarRemoteContributions. The plan is fixed: the processes
     * exchange the sizes of their send plans, so that the receive buffers are
     * sized without a collective handshake at each quadrature pass
     */
    void buildMortarContactElementsParallel(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& boundary_attributes);
    /*!
     * \brief build the reference data of one mortar contact element: the
     * quadrature, the element-local primal mass matrix and the dual basis
     * transformation `A_e = D_e M_e^{-1}`, see the documentation of the
     * nested structure and issue #553
     * \param[in] mesh: mesh owning the boundary element
     * \param[in] i: index of the boundary element in the mesh
     * \param[in] tr: transformation of the boundary element
     * \param[in] be: trace finite element of the boundary element
     * \param[in] dofs: true degrees of freedom of the element nodes, ordered
     * by node then by component, in the numbering of the caller (local and
     * global numberings are merged in sequential computations)
     * \param[in] rows: candidate rows of the element nodes, in the node
     * order: -1 for a node owned by another process in parallel computations
     * \throws std::runtime_error if the geometry is not supported, if the
     * trace finite element is not scalar or if the degrees of freedom do not
     * match the finite element nodes
     * \note the quadrature integrates the polynomials of the element-local
     * mass matrices exactly and the non polynomial gap integrands to the
     * order of the dual basis, see the dual mortar report of the
     * bibliography
     */
    MortarContactElement buildMortarContactElementData(
        const mfem::Mesh& mesh,
        const int i,
        mfem::ElementTransformation& tr,
        const mfem::FiniteElement& be,
        const std::vector<std::vector<int>>& dofs,
        const std::vector<int>& rows);
    /*!
     * \brief orient the elements of the mortar discretization and check the
     * orientation of the rigid body normal
     * \param[in, out] ctx: execution context
     * \param[in] orient_normals: if true, the normal of the rigid body is
     * oriented with the normal of the elastic boundary. If false, the normal
     * of the rigid body is known to be outward
     * \param[in] t: time at which the normal of the rigid body is evaluated
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the
     * normal of the rigid body vanishes or if it is orthogonal to the
     * boundary normal at one of the contact elements while being oriented
     */
    bool orientMortarElements(Context& ctx,
                              const bool orient_normals,
                              const real t) noexcept;
    /*!
     * \brief quadrature pass over the mortar contact elements
     * \param[in, out] ctx: execution context
     * \param[in] t: time at which the rigid body outer surface is evaluated
     * \param[in] u: current estimate of the unknowns, nullptr at the
     * reference position of the quadrature points
     * \param[in] rebuild_rows: if true, the candidate rows and the row
     * normals are rebuilt from the evaluated normals, else they are left
     * unchanged
     * \param[out] new_matrix: rebuilt candidate rows, null if
     * `rebuild_rows` is false. The matrix is built into a local and the
     * caller commits it on success only, as in `refreshRowGeometry`
     * \param[out] new_normals: normalized directions of the rebuilt rows,
     * empty if `rebuild_rows` is false
     * \param[out] new_gaps: weighted gap of each candidate row,
     * `int Phi_i g_n dA`, positive as long as the contact does not
     * penetrate: at the reference position of the quadrature points if `u`
     * is null, else at their deformed position
     * \param[out] normal_change: largest change of the row normals since
     * the previous pass, zero if `rebuild_rows` is false
     * \param[out] gap_change: largest change of the weighted gaps since the
     * previous pass
     * \return true on success, false on failure
     * \note the body allocates and calls the user-supplied distance and
     * normal functions of the general bodies: a throwing call is registered,
     * never propagated out of this noexcept function, see the A34 pattern
     */
    bool computeMortarQuadrature(
        Context& ctx,
        const real t,
        const mfem::Vector* u,
        const bool rebuild_rows,
        std::unique_ptr<mfem::SparseMatrix>& new_matrix,
        std::vector<mfem::Vector>& new_normals,
        std::vector<real>& new_gaps,
        real& normal_change,
        real& gap_change) noexcept;
    /*!
     * \brief refresh the rows of the mortar discretization at the deformed
     * position of the quadrature points
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns
     * \param[out] gaps: weighted gap of each candidate row at the deformed
     * position of the quadrature points
     * \param[out] normal_change: largest change of the row normals since
     * the previous refresh
     * \param[out] gap_change: largest change of the weighted gaps since the
     * previous refresh
     * \return true on success, false on failure
     * \note this is the mortar counterpart of `refreshRowGeometry`: the
     * candidate rows, the stored normals and the row gaps are committed on
     * success only, so that a failure leaves the constraint unchanged, as
     * in the A33 audit finding
     */
    bool refreshMortarRowGeometry(Context& ctx,
                                  const mfem::Vector& u,
                                  std::vector<real>& gaps,
                                  real& normal_change,
                                  real& gap_change) noexcept;
    /*!
     * \brief gather the estimate of the unknowns in the global true degree of
     * freedom numbering, parallel computations of the mortar discretization
     * only
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the unknowns, numbered in the local
     * true degrees of freedom
     * \return true on success, false on failure
     * \note the quadrature points of the contact elements and the folding of
     * the rows acting on remote essential degrees of freedom require the
     * values of the degrees of freedom owned by the other processes: they are
     * read here from the gathered estimate. The global true degree of freedom
     * numbering is the prefix sum of the local true sizes in process order,
     * the one assumed by the enforcement, see issue #572. The gather is a
     * collective operation: the method is called on all the processes, from
     * the mortar paths which are themselves collective
     */
    bool syncMortarRemoteData(Context& ctx,
                              const mfem::Vector& u) noexcept;
    /*!
     * \brief exchange the contact elements, parallel computations of the
     * mortar discretization only
     * \param[in, out] ctx: execution context
     * \return true on success, false on failure
     * \note the row of a node integrates the contact elements containing it,
     * and those elements are owned by the processes carrying them: a process
     * sends the reference data of the contact elements it owns to the
     * processes owning their nodes, which append them to their contact
     * elements, so that every process computes the complete rows of its own
     * nodes. The reference data of an element are fixed by the reference
     * geometry, hence the exchange is a one-shot operation, performed after
     * the orientation of the local contact elements: the received elements
     * carry the orientation factor computed by the owning process. The
     * degrees of freedom of the element nodes are numbered in the global true
     * degree of freedom numbering and the rows are remapped to the rows of
     * the receiving process, -1 for a node owned by another process. This is
     * a collective operation: all the processes perform the exchanges, those
     * without anything to exchange contributing empty messages
     */
    bool exchangeMortarContactElements(Context& ctx) noexcept;
    /*!
     * \brief gather the reference state of the contact nodes, parallel
     * computations of the mortar discretization with friction only
     * \param[in, out] ctx: execution context
     * \return true on success, false on failure
     * \note the integrated tangential rows of the sticking nodes interpolate
     * the weighted tangential displacement at the beginning of the time step,
     * relative to the rigid body, over the contact elements containing the
     * node: `row_reference_displacements + row_body_displacements`. Those
     * vectors are stored per local candidate row, but the elements containing
     * a node may be owned by the other processes, and the nodes of those
     * elements may be owned by the other processes as well: the sum is
     * gathered here in the global true degree of freedom numbering, indexed by
     * the global true degree of freedom of the first component of each contact
     * node, so that a process reads the reference state of any node of the
     * contact elements it uses. The body displacement depends on the current
     * estimate of the unknowns under the finite strain hypothesis, hence the
     * gather is refreshed at each refresh of the row geometry. This is a
     * collective operation
     * \see syncMortarRemoteData, computeMortarTangentRows
     */
    bool syncMortarReferenceState(Context& ctx) noexcept;
    /*!
     * \brief is the global true degree of freedom `g` owned by this process,
     * parallel computations of the mortar discretization only
     * \param[in] g: global true degree of freedom
     * \return true if `g` belongs to the range of local true degrees of
     * freedom of the process, false otherwise
     * \see true_dof_offsets_local
     */
    [[nodiscard]] bool isLocalMortarDof(const int g) const noexcept;
    /*!
     * \brief owner process of the global true degree of freedom `g`, parallel
     * computations of the mortar discretization only
     * \param[in] g: global true degree of freedom
     * \return the rank of the process owning `g`
     * \see true_dof_offsets_local
     */
    [[nodiscard]] int mortarDofOwner(const int g) const noexcept;
    /*!
     * \brief value of the global true degree of freedom `g` at the estimate
     * of the unknowns, parallel computations of the mortar discretization
     * only
     * \param[in] g: global true degree of freedom
     * \param[in] u: local estimate of the unknowns: it provides the values of
     * the local degrees of freedom, the remote ones being read from
     * mortar_u_full, see syncMortarRemoteData
     * \return the value of the degree of freedom `g`
     */
    [[nodiscard]] real mortarDofValue(const int g,
                                      const mfem::Vector& u) const noexcept;
    /*!
     * \brief action of the full candidate rows of the mortar discretization
     * at the estimate of the unknowns, parallel computations only
     * \param[in] u: estimate of the unknowns, numbered in the local true
     * degrees of freedom
     * \param[out] out: `out[r] = row_r . u`, the rows being read from
     * row_full_entries: the columns acting on the degrees of freedom owned by
     * the other processes require the gathered estimate, see
     * syncMortarRemoteData. It is the counterpart of the product of the
     * candidate matrix by `u`, which holds the local columns only
     */
    void computeMortarRowActions(const mfem::Vector& u,
                                 mfem::Vector& out) const;
    /*!
     * \brief accumulate the curvature term of the consistent linearization
     * of the active rows of the mortar discretization into a matrix
     * \param[in, out] hessian: the matrix is accumulated as
     * `hessian += sum_i lambda_i sum_e sum_q sum_k sum_l Phi_i(xi_q) w_q
     * N_k N_l sigma_e Hess d(x_q)`, where the sums run over the active
     * rows, the contact elements containing them, their quadrature points
     * and their nodes, `Phi_i` is the dual shape function of the row,
     * `d(x, t)` the signed distance to the rigid body outer surface. The
     * term vanishes under the small strain hypothesis and for the flat
     * bodies. The linearization is incomplete (quasi-Newton) if
     * the curvature is not available, see
     * AbstractRigidBody2D::distanceHessian
     * \param[in] row_multipliers: Lagrange multipliers of the active rows,
     * in the order of the rows of `getConstraintMatrix`
     * \param[in] u: current estimate of the unknowns
     */
    void accumulateMortarCurvatureHessian(mfem::SparseMatrix& hessian,
                                          const mfem::Vector& row_multipliers,
                                          const mfem::Vector& u) const noexcept;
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
     * \param[out] gap_change: largest change of the scaled row gaps since the
     * previous refresh
     * \return true on success, false on failure
     * \note the candidate rows, the stored normals and the row gaps are
     * committed on success only, so that a failure leaves the constraint
     * unchanged, as in `updateActiveSet`, see the A33 audit finding
     * \warning it fails and a message is registered in the context if the
     * signed distance to the rigid body outer surface is not finite at one of
     * the contacted boundary nodes
     */
    bool refreshRowGeometry(Context& ctx,
                            const mfem::Vector& u,
                            std::vector<real>& distances,
                            real& normal_change,
                            real& gap_change) noexcept;
    /*!
     * \brief the scaled row gap conjugate to the row direction: the right
     * hand side of the row of the node `i` is `-h_i sigma_i d_i`, `h_i` the
     * row scale (the norm of the unit row direction), `sigma_i` the
     * orientation factor and `d_i` the physical gap (positive when the node
     * is clear of the body). The sign convention is the trickiest invariant
     * of the constraint: the helpers fixing it are the single source of the
     * conversions, see the audit of the constraint enforcement
     * \param[in] scale: row scale
     * \param[in] sigma: orientation factor
     * \param[in] d: physical gap
     */
    [[nodiscard]] static real scaledGap(const real scale,
                                        const real sigma,
                                        const real d) noexcept {
      return -scale * sigma * d;
    }
    /*!
     * \brief recover the physical gap from the stored row gap: the stored
     * gap reads `row . u - h sigma d` (the refreshed rows, `u` the
     * displacement at the refresh) or `-h sigma d` (the frozen rows, small
     * strain hypothesis), so subtracting the row action at the current
     * estimate and dividing by the row scale recovers the gap `-sigma d` in
     * both cases. It is positive if the node does not penetrate the body,
     * whatever the sign of the function which defines the body
     * \param[in] row_action: the row action `row . u` at the current
     * estimate
     * \param[in] stored_gap: the stored row gap
     * \param[in] scale: row scale
     */
    [[nodiscard]] static real physicalGap(const real row_action,
                                          const real stored_gap,
                                          const real scale) noexcept {
      return (stored_gap - row_action) / scale;
    }
    /*!
     * \brief add the derivative of the normal force of a node with respect to
     * its displacement, which is due to the rotation of the normal of a curved
     * body
     * \param[in, out] hessian: matrix to which the terms are added
     * \param[in] r: candidate row
     * \param[in] normal_force: normal force of the node
     * \param[in] u: current estimate of the unknowns
     */
    void addNodeCurvature(mfem::SparseMatrix& hessian,
                          const int r,
                          const real normal_force,
                          const mfem::Vector& u) const;
    /*!
     * \brief compute the scaled gap `-h_i sigma_i d(x_i, t)` of each candidate
     * row, at the reference position of the boundary nodes
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \param[in] row_sigmas: scaling factors `sigma_i` of the candidate rows
     * \param[out] row_gaps_out: scaled gaps
     * \return true on success, false on failure
     * \warning it fails and a message is registered in the context if the
     * signed distance to the rigid body outer surface is not finite at one of
     * the contacted boundary nodes
     */
    bool computeRowGaps(Context& ctx,
                        const real t,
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
    //! sum of these rows if the node belongs to several boundaries. Under
    //! the mortar discretization, it is the nodal weight `w_i` of the dual
    //! basis, the sum of the integrals of the primal shape functions of the
    //! node over the contact elements: the normal force carried by the node
    //! is `lambda_i w_i`, see `buildMortarContactElements`
    std::vector<real> row_scales;
    //! \brief contact discretization, `NodeToSegment` (the default) or
    //! `Mortar`, see `setDiscretization` and issue #553
    std::string discretization = node_to_segment_discretization_name;
    //! \brief contact elements of the mortar discretization, empty under
    //! the node-to-segment discretization
    std::vector<MortarContactElement> mortar_contact_elements;
    /*!
     * \brief contact elements containing the node of each candidate row,
     * with the local index of the node in the element, in the row order:
     * it drives the accumulation of the rows and of the curvature term of
     * the mortar discretization, see `buildMortarContactElements` and
     * `accumulateMortarCurvatureHessian`
     */
    std::vector<std::vector<std::pair<int, int>>> row_mortar_elements;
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
    /*!
     * \brief clearance cutoff of the interior point resolution: a candidate
     * node whose clearance at the current estimate exceeds it is withheld
     * from the second-order cone complementarity problem, see
     * `resolveInteriorPointContact`. It is ten times the characteristic
     * length of the contacted boundary (the largest edge length of its
     * boundary elements), computed once in the constructor. The clearances
     * are evaluated again at each resolution, and
     * `areInteriorPointContactLawsSatisfied` rejects an estimate at which a
     * withheld node penetrates the rigid body: the converged solution does not
     * depend on the cutoff. It is infinite when the characteristic length
     * cannot be computed (no cutoff)
     */
    real clearance_cutoff = std::numeric_limits<real>::infinity();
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
    //! \brief the semi-multiplier workspaces of `updateFrictionState`: the
    //! vectors are allocated once and zeroed at the beginning of each call,
    //! as a freshly constructed vector would be (the `gap_work` pattern)
    mutable mfem::Vector al_lambda_work;
    mutable mfem::Vector al_lambda_new_work;
    mutable mfem::Vector al_lambda_acc_work;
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
    //! \brief name of the node-to-segment contact discretization
    static constexpr const auto node_to_segment_discretization_name =
        "NodeToSegment";
    //! \brief name of the mortar contact discretization, see issue #553
    static constexpr const auto mortar_discretization_name = "Mortar";
    //! \brief default value of the Uzawa tolerance of the augmented
    //! Lagrangian friction model
    static constexpr real default_uzawa_tolerance = real{1e-9};
    //! \brief relative tolerance on the motion of the lagged semi-multipliers
    //! of the outer Uzawa iteration of the augmented Lagrangian friction
    //! method, selected by the UzawaTolerance parameter of the Coulomb
    //! friction model, 1e-9 by default
    real uzawa_tolerance = default_uzawa_tolerance;
    //! \brief schedule parameters of the interior point resolution of the
    //! Coulomb friction law, selected by the Method parameter of the
    //! friction model, parsed by parseFrictionModel and committed on success
    InteriorPointFriction::Parameters interior_point_parameters;
    //! \brief interior point resolution component of the Coulomb friction
    //! law: the barrier law, the schedule, the ball fraction-to-the-boundary
    //! rule and the cone radii, configured by initializeFrictionState when
    //! the Method parameter selects the interior point resolution. Mutable:
    //! the component is queried through the const hooks of the resolution
    mutable InteriorPointFriction ipf;
    //! \brief friction forces of the interior point resolution, flat, one
    //! block of `mesh_dimension - 1` entries per candidate row, in the
    //! tangent basis: the physical friction forces, opposite to the slip in
    //! the sliding states, corrected by the coupled Newton iteration of the
    //! extended system, see
    //! ConstraintEnforcement::assembleCoupledSystemWithFriction
    mutable mfem::Vector ipf_friction_forces;
    //! \brief workspace of the re-interiorization of the interior point
    //! friction forces: it holds the projection made by
    //! InteriorPointFriction::interiorizeForces, whose norm is the motion of
    //! the friction state reported as the variation, see updateFrictionState
    mfem::Vector ipf_friction_forces_work;
    //! \brief cone radii of the interior point resolution, one per candidate
    //! row: `c_i = mu P_i`, refreshed from the normal forces at the
    //! active-set iterations, see updateFrictionState
    mutable mfem::Vector ipf_cone_radii;
    //! \brief saved state of the interior point resolution, restored by
    //! revert: the friction forces, the cone radii and the barrier parameter
    //! at the beginning of the time step
    mfem::Vector saved_ipf_friction_forces;
    mfem::Vector saved_ipf_cone_radii;
    real saved_ipf_barrier = 0.0;
    //! \brief normal forces resolved by the reduced SOCCP (scope 2), one per
    //! candidate row: the compression in physical units; empty until the
    //! resolution runs at the first Newton iterate of the resolution
    mutable mfem::Vector ip_contact_normal_forces;
    //! \brief friction forces resolved by the reduced SOCCP (scope 2), flat,
    //! one block of `mesh_dimension - 1` entries per candidate row, in the
    //! tangent basis of the rows
    mutable mfem::Vector ip_contact_friction_forces;
    //! \brief value of `ip_contact_normal_forces` at the beginning of the time
    //! step
    mfem::Vector saved_ip_contact_normal_forces;
    //! \brief value of `ip_contact_friction_forces` at the beginning of the
    //! time step
    mfem::Vector saved_ip_contact_friction_forces;
    //! \brief gaps predicted by the last linearized problem (scope 2), one per
    //! candidate row
    mfem::Vector ip_contact_gaps;
    //! \brief slips predicted by the last linearized problem (scope 2), one
    //! per candidate row
    std::vector<mfem::Vector> ip_contact_slips;
    //! \brief stiffness of the candidate nodes used to scale the last
    //! linearized problem (scope 2), null if no problem has been resolved
    real ip_contact_stiffness = real{};
    //! \brief largest normal force of the last linearized problem (scope 2)
    real ip_contact_largest_force = real{};
    //! \brief largest product of a contact force and of the associated gap and
    //! slip in the last linearized problem (scope 2), which is null if the
    //! contact laws are satisfied
    real ip_contact_complementarity = real{};
    //! \brief distributed contact load resolved by the reduced SOCCP (scope 2)
    //! under the mortar discretization (issue #637), in the true degree of
    //! freedom numbering: the reaction of the mortar rows mapped back to the
    //! structure, `B_t^T r`, which spreads the nodal reactions over the degrees
    //! of freedom of the contact elements. It is the load the reduced SOCCP
    //! balance belongs to, so it enters the residual in place of the collocated
    //! nodal loads of the node-to-segment discretization, which coincide with
    //! it when the biorthogonality condition collapses the mortar rows to the
    //! nodal rows. Empty until the resolution runs, and under the
    //! node-to-segment discretization
    mutable mfem::Vector ip_contact_mortar_load;
    //! \brief the interior point friction unknown set of the last
    //! updateFrictionState call: when the set changes (a node comes into or
    //! leaves contact under compression), the enforcement records, built
    //! with the previous set, are stale and the constraint data are rebuilt
    std::vector<int> last_ipm_update_set;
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
    //! \brief index of the processor-local exposed row of each tangential
    //! direction of each candidate row, or -1: in parallel computations of
    //! the mortar discretization, the tangential rows whose columns span
    //! several processes are emitted as global rows, see getGlobalRows, and
    //! have no processor-local row index, see rebuildExposedData and issue
    //! #640. The entries are indexed by `r * (mesh_dimension - 1) + k`. This
    //! array is unused in sequential computations, where the tangential rows
    //! are contiguous, see exposed_tangential_rows and getExposedTangentRow
    std::vector<int> exposed_tangent_row_ids;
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
    //! \brief the last estimate of the unknowns seen by the constraint, set
    //! by initializeActiveSet, updateActiveSet and refreshConstraintRows: it
    //! drives the folding of the exposed rows into the right-hand side, the
    //! columns acting on the essential degrees of freedom being removed from
    //! the exposed rows and their action at this estimate being subtracted
    //! from the right-hand side, see rebuildExposedData. It is empty until
    //! the first estimate is seen and cleared by revert
    mfem::Vector last_contact_u;
    //! \brief action of each exposed row on the essential degrees of freedom
    //! at the last estimate of the unknowns, in the order of the exposed
    //! rows: it is subtracted from the right-hand side of the exposed rows,
    //! see fillExposedRHS. It vanishes for the rows which do not act on the
    //! essential degrees of freedom
    std::vector<real> exposed_row_folds;
    //! \brief right-hand side of the integrated tangential rows of the mortar
    //! discretization, in the order of the exposed rows: the weighted
    //! tangential displacement at the beginning of the time step, folded into
    //! the right-hand side, see computeMortarTangentRows. It is read by
    //! fillExposedRHS for the tangential rows of the sticking nodes under the
    //! mortar discretization and the augmented Lagrangian friction
    std::vector<real> mortar_tangent_rhs;
    /*!
     * \brief the global rows of the mortar discretization in parallel
     * computations: a row whose columns span several processes cannot be
     * processor-local, so it is emitted as a global row, whose columns are
     * numbered in the global true degree of freedom numbering, see
     * AbstractConstraint::getGlobalRows. The matrix is null if this process
     * emits no global row, as in sequential computations and under the
     * node-to-segment discretization
     */
    std::unique_ptr<mfem::SparseMatrix> global_rows;
    //! \brief right-hand side of the global rows, see getGlobalRowsRHS
    mfem::Vector global_rhs;
    //! \brief index of the global row of each candidate row, -1 if the row of
    //! the node is processor-local or is not exposed: it maps the candidate
    //! rows to the rows of getGlobalRows, see rebuildExposedData
    std::vector<int> exposed_global_rows;
    //! \brief action of each global row on the essential degrees of freedom
    //! at the last estimate of the unknowns, in the order of the global rows:
    //! it is subtracted from the right-hand side of the global rows, see
    //! rebuildExposedData. It vanishes for the global rows which do not act on
    //! the essential degrees of freedom
    std::vector<real> global_row_folds;
    //! \brief candidate row of each global row, in the order of the global
    //! rows: the inverse of exposed_global_rows, see rebuildExposedData
    std::vector<int> global_row_candidates;
    /*!
     * \brief full entries of the candidate rows of the mortar discretization,
     * in the candidate order: the entries of the row of the node `r`, ordered
     * as they are assembled, `entries[j].first` being the global true degree
     * of freedom and `entries[j].second` the entry. The row of a node is
     * computed by the process owning the node, from all the contact elements
     * containing it, so these entries are complete: they act on the degrees
     * of freedom owned by the other processes as well. The candidate matrix
     * holds the local columns only, so these entries drive the split of the
     * exposed rows into their processor-local and global parts and the action
     * of the full rows, see rebuildExposedData and computeMortarRowActions
     */
    std::vector<std::vector<std::pair<int, real>>> row_full_entries;
    //! \brief estimate of the unknowns gathered in the global true degree of
    //! freedom numbering, parallel computations of the mortar discretization
    //! only: it provides the values of the degrees of freedom owned by the
    //! other processes, which the quadrature points of the contact elements
    //! and the folding of the rows acting on remote essential degrees of
    //! freedom require, see syncMortarRemoteData
    mfem::Vector mortar_u_full;
    /*!
     * \brief reference state of the contact nodes gathered in the global true
     * degree of freedom numbering, parallel computations of the mortar
     * discretization with friction only: for each contact node, the sum
     * `row_reference_displacements + row_body_displacements` of its candidate
     * row, indexed by the global true degree of freedom of the first component
     * of the node. It provides the reference state of the nodes of the contact
     * elements owned by the other processes, which the integrated tangential
     * rows interpolate, see syncMortarReferenceState and
     * computeMortarTangentRows
     */
    std::map<int, std::vector<real>> mortar_reference_state;
    //! \brief offset of the local true degrees of freedom in the global true
    //! degree of freedom numbering, parallel computations only: the global
    //! numbering is the prefix sum of the local true sizes in process order,
    //! the one assumed by the enforcement, see issue #572. It is gathered by
    //! syncMortarRemoteData
    std::vector<long long> true_dof_offsets_local;
    //! \brief offset of the local true degrees of freedom of this process in
    //! the global true degree of freedom numbering, parallel computations
    //! only, see true_dof_offsets_local
    long long true_dof_offset_local = 0;
    //! \brief end of the global true degree of freedom numbering, parallel
    //! computations only, see true_dof_offsets_local
    long long true_dof_end_local = 0;
    /*!
     * \brief number of contact elements owned by this process, parallel
     * computations of the mortar discretization only: mortar_contact_elements
     * holds, after the exchange of the contact elements, the elements owned
     * by this process followed by the elements received from the other
     * processes, which contain nodes owned by this process. The elements
     * owned by this process are the first `n_local_contact_elements` ones:
     * they are the ones whose orientation is computed and whose reference
     * data are sent to the processes owning their nodes, see
     * exchangeMortarContactElements
     */
    std::size_t n_local_contact_elements = 0;
    //! \brief map from the global true degree of freedom of the first
    //! component of a contacted node to its candidate row, parallel
    //! computations of the mortar discretization only: it locates the row
    //! receiving the contribution of a received contact element, see
    //! exchangeMortarContactElements
    std::map<int, int> mortar_row_of_global_dof;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX */
