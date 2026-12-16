/*!
 * \file   include/MFEMMGIS/RigidBodyUnilateralContact.hxx
 * \brief  This file declares the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_RIGIDBODYUNILATERALCONTACT_HXX
#define LIB_MFEM_MGIS_RIGIDBODYUNILATERALCONTACT_HXX

#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ContactConstraintBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;

  /*!
   * \brief a unilateral multi-point constraint describing the contact of a
   * boundary on a rigid body
   *
   * The outer surface of the rigid body is defined by the implicit surface
   * `f(x, y, z, t) = 0` (or `f(x, y, t) = 0` in 2D), which is provided by the
   * user with the `defineRigidBodyOuterSurface` method, together with the
   * derivatives of `f` with respect to the spatial coordinates, which define
   * the normal of the rigid body outer surface. For each node `i` of the
   * contacted boundary, with `n_b,i` the outward unit normal of the elastic
   * boundary and `x_i` the reference position of the node, the normal of the
   * rigid body outer surface is oriented as
   *
   * ```
   * sigma_i = sign(grad f(x_i, 0) . n_b,i)
   * n_r,i   = sigma_i grad f(x_i, 0) / |grad f(x_i, 0)|
   * ```
   *
   * so that it is aligned with the boundary normal and the initial gap
   *
   * ```
   * g_i(t) = -sigma_i f(x_i, t) / |grad f(x_i, t)|
   * ```
   *
   * is positive. The constraint reads
   *
   * ```
   * n_r,i . u_i <= g_i(t)
   * ```
   *
   * : the node may move away from the rigid body freely, but it cannot
   * penetrate it. It is handled by the same active-set method as
   * `FractureSurfaceConstraint`: the rows of the active set are exposed to
   * the solver as equalities `h_i n_r,i . u_i = h_i g_i(t)`, where `h_i` is
   * the boundary element scale of the node, and the multipliers on the active
   * rows are the contact pressures.
   *
   * \warning the contact is handled at the beginning of each time step: the
   * gap and, for a body whose pose evolves in time, the contact normal are
   * refreshed with the time at the end of the time step and are frozen
   * during the time step. For a body whose shape and whose surface
   * derivatives do not depend on time
   * (`defineRigidBodyOuterSurfaceWithFixedShape`), the contact normal is
   * frozen at its initial evaluation, which is exact
   * \warning the contacted boundary shall be a true boundary whose normals
   * point outward, as the orientation of the rigid body normal presumes that
   * the boundary normals are oriented outward; an exception is thrown otherwise
   * \note the vector dimension of the finite element space must be equal to
   * the spatial dimension of the mesh; an exception is thrown otherwise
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
     * the mesh. The rigid body outer surface shall be defined with
     * `defineRigidBodyOuterSurface` before the constraint is added to the
     * problem, else a failure is registered when the constraint values are
     * updated
     */
    RigidBodyUnilateralContact(const FiniteElementDiscretization& fed,
                               std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries
     * on which the unilateral contact is prescribed. Integers are
     * interpreted as boundary identifiers and strings as regular
     * expressions selecting boundaries by names. Both parameters are
     * mutually exclusive;
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if no boundary is selected or if one
     * of the selected boundaries does not correspond to any boundary element
     * of the mesh. The rigid body outer surface shall be defined with
     * `defineRigidBodyOuterSurface` before the constraint is added to the
     * problem, else a failure is registered when the constraint values are
     * updated
     * \see ConstraintFactory
     */
    RigidBodyUnilateralContact(const FiniteElementDiscretization& fed,
                               const Parameters& params);
    /*!
     * \brief define the outer surface of the rigid body in 2D
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y, t) = 0`
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`
     * \warning an exception is thrown if the mesh is not two dimensional, if
     * the gradient of `f` vanishes at one of the constrained nodes or if it
     * is orthogonal to the boundary normal at one of the constrained nodes
     * \throws std::runtime_error if the evaluation of the surface or of its
     * derivatives fails
     */
    void defineRigidBodyOuterSurface(
        std::function<real(real, real, real)> f,
        std::function<real(real, real, real)> df_dx,
        std::function<real(real, real, real)> df_dy);
    /*!
     * \brief define the outer surface of the rigid body in 3D
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y, z, t) = 0`
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`
     * \param[in] df_dz: function defining the derivative of `f` with respect
     * to `z`
     * \warning an exception is thrown if the mesh is not three dimensional, if
     * the gradient of `f` vanishes at one of the constrained nodes or if it
     * is orthogonal to the boundary normal at one of the constrained nodes
     * \throws std::runtime_error if the evaluation of the surface or of its
     * derivatives fails
     */
    void defineRigidBodyOuterSurface(
        std::function<real(real, real, real, real)> f,
        std::function<real(real, real, real, real)> df_dx,
        std::function<real(real, real, real, real)> df_dy,
        std::function<real(real, real, real, real)> df_dz);
    /*!
     * \brief define the outer surface of the rigid body in 2D, for a body
     * whose shape and whose surface derivatives do not depend on time
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y) = 0`; the time argument is ignored
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`; the time argument is ignored
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`; the time argument is ignored
     * \note the contact normals are frozen at their initial evaluation, which
     * is exact for a body whose shape and whose surface derivatives do not
     * depend on time; see `defineRigidBodyOuterSurface` for a body whose pose
     * evolves in time, whose normals are refreshed at the beginning of each
     * time step
     * \warning an exception is thrown if the mesh is not two dimensional, if
     * the gradient of `f` vanishes at one of the constrained nodes or if it
     * is orthogonal to the boundary normal at one of the constrained nodes
     * \throws std::runtime_error if the evaluation of the surface or of its
     * derivatives fails
     */
    void defineRigidBodyOuterSurfaceWithFixedShape(
        std::function<real(real, real, real)> f,
        std::function<real(real, real, real)> df_dx,
        std::function<real(real, real, real)> df_dy);
    /*!
     * \brief define the outer surface of the rigid body in 3D, for a body
     * whose shape and whose surface derivatives do not depend on time
     * \param[in] f: function defining the outer surface of the rigid body:
     * the surface reads `f(x, y, z) = 0`; the time argument is ignored
     * \param[in] df_dx: function defining the derivative of `f` with respect
     * to `x`; the time argument is ignored
     * \param[in] df_dy: function defining the derivative of `f` with respect
     * to `y`; the time argument is ignored
     * \param[in] df_dz: function defining the derivative of `f` with respect
     * to `z`; the time argument is ignored
     * \note the contact normals are frozen at their initial evaluation, which
     * is exact for a body whose shape and whose surface derivatives do not
     * depend on time; see `defineRigidBodyOuterSurface` for a body whose pose
     * evolves in time, whose normals are refreshed at the beginning of each
     * time step
     * \warning an exception is thrown if the mesh is not three dimensional, if
     * the gradient of `f` vanishes at one of the constrained nodes or if it
     * is orthogonal to the boundary normal at one of the constrained nodes
     * \throws std::runtime_error if the evaluation of the surface or of its
     * derivatives fails
     */
    void defineRigidBodyOuterSurfaceWithFixedShape(
        std::function<real(real, real, real, real)> f,
        std::function<real(real, real, real, real)> df_dx,
        std::function<real(real, real, real, real)> df_dy,
        std::function<real(real, real, real, real)> df_dz);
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
    bool updateActiveSet(Context& ctx, const mfem::Vector& u) noexcept override;
    bool releaseTensileRows(
        Context& ctx, const mfem::Vector& row_multipliers) noexcept override;
    bool addFrictionContribution(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& u_ref,
        const mfem::Vector& normal_multipliers,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) noexcept override;
    bool addFrictionEquilibriumCouplings(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& normal_multipliers,
        mfem::Array<int>& normal_rows,
        mfem::Array<int>& cols,
        mfem::Array<real>& coeffs) noexcept override;
    bool updateFrictionState(Context& ctx,
                             const mfem::Vector& u,
                             const mfem::Vector& u_ref,
                             const mfem::Vector& multipliers,
                             bool& changed,
                             bool& moved) noexcept override;
    /*!
     * \brief update the normal and tangential penalty parameters of the
     * AugmentedLagrangian friction resolution method from the diagonal of
     * the jacobian of the problem at the contact degrees of freedom
     * \param[in, out] ctx: execution context
     * \param[in] u: current estimate of the solution
     * \param[in] diag: diagonal of the jacobian of the problem, indexed by
     * the global degrees of freedom; in parallel computations only the
     * entries owned by the calling process are filled, which suffices since
     * the candidate rows of the process only reference owned degrees of
     * freedom
     * \return true on success
     * \note the Uzawa iteration of the AugmentedLagrangian method requires
     * the normal and tangential contact stiffnesses, which are estimated
     * from the diagonal of the jacobian at the degrees of freedom of each
     * candidate row: the normal estimate is the normal contraction of the
     * diagonal and the tangential estimate the tangential contraction, both
     * under the assumption that the diagonal dominates the condensation of
     * the rest of the structure. The parameters are clamped at zero: a
     * non positive estimate freezes the corresponding part of the reaction
     */
    bool updateContactStiffnessEstimates(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& diag) noexcept override;
    bool getPrescribedMultipliers(Context& ctx,
                                  const mfem::Vector& multipliers,
                                  mfem::Array<int>& rows,
                                  mfem::Vector& targets) noexcept override;
    bool prepareFrictionTrial(Context& ctx,
                              const mfem::Vector& u_ref,
                              bool& probed) noexcept override;
    bool resolveFrictionTrial(Context& ctx,
                              const mfem::Vector& multipliers,
                              bool& changed) noexcept override;
    bool abortFrictionTrial(Context& ctx) noexcept override;
    bool resetFrictionReStickProbes(Context& ctx) noexcept override;
    bool commitFrictionPlasticState(Context& ctx) noexcept override;
    /*!
     * \brief indices of the exposed rows constraining the normal
     * displacement, ordered as the candidate rows, or -1 for the candidate
     * rows which are not exposed
     *
ote the tangential rows locking the tangential displacement of the
     * sticking nodes of the FrictionForce method, and the tangential rows of
     * the FixedMultiplier method, are exposed in addition to the normal
     * rows, see getFrictionMethod
     */
    [[nodiscard]] const std::vector<int>& getExposedNormalRows()
        const noexcept {
      return this->exposed_normal_rows;
    }
    /*!
     * \brief index of the first exposed tangential row of each candidate
     * row, or -1 if the candidate row exposes no tangential row: the tangential
     * rows are exposed for the sticking nodes of the FrictionForce and
     * SemiSmoothNewton methods and for every non shared active node of the
     * FixedMultiplier method
     */
    [[nodiscard]] const std::vector<int>& getExposedTangentRows()
        const noexcept {
      return this->row_first_tangent_row;
    }
    /*!
     * \brief contact reaction of each candidate row of the
     * AugmentedLagrangian friction resolution method, ordered as the
     * candidate rows: the reaction is the residual-conjugate contact force
     * applied as an external load, one component per degree of freedom of
     * the node. Its normal component is the normal contact force, which is
     * non negative by construction, and its tangential component lies within
     * the Coulomb disk of radius the friction coefficient times the normal
     * contact force
     */
    [[nodiscard]] const std::vector<mfem::Vector>&
    getAugmentedLagrangianReactions() const noexcept {
      return this->row_al_reactions;
    }
    /*!
     * \brief unit normal of the rigid body outer surface at the node
     * associated with each candidate row, ordered as the candidate rows;
     * the normal points at the rigid body, see the documentation of the
     * class
     */
    [[nodiscard]] const std::vector<mfem::Vector>& getContactNormals()
        const noexcept {
      return this->row_contact_normals;
    }
    /*!
     * \brief returns true if the contact involves friction
     * \see getFrictionModel and getFrictionCoefficient
     */
    [[nodiscard]] bool hasFriction() const noexcept override {
      return !friction_model.empty();
    }
    /*!
     * \brief get the name of the friction model selected by the
     * FrictionModel parameter
     * \return the name of the friction model, the empty string when the
     * contact is frictionless
     * \see getFrictionCoefficient
     */
    [[nodiscard]] const std::string& getFrictionModel() const noexcept {
      return friction_model;
    }
    /*!
     * \brief get the friction coefficient selected by the FrictionModel
     * parameter
     * \return the friction coefficient, zero when the contact is
     * frictionless
     * \see getFrictionModel
     */
    [[nodiscard]] real getFrictionCoefficient() const noexcept {
      return friction_coefficient;
    }
    /*!
     * \brief get the name of the friction resolution method selected by the
     * Method parameter of the Coulomb friction model
     * \return the name of the method, `FrictionForce` by default
     * \see getFrictionModel and getFrictionCoefficient
     */
    [[nodiscard]] const std::string& getFrictionMethod()
        const noexcept override {
      return friction_method;
    }
    /*!
     * \brief get the regularization parameter of the Coulomb friction model
     * \return the regularization parameter selected by the Regularization
     * parameter of the Coulomb friction model, zero when it is absent, which
     * is only meaningful for the `Regularized` friction resolution method,
     * where it is required
     * \see getFrictionMethod and getFrictionCoefficient
     */
    [[nodiscard]] real getRegularization() const noexcept {
      return regularization;
    }
    /*!
     * \brief get the tangential contact stiffness of the Coulomb friction
     * model
     * \return the tangential stiffness selected by the TangentialStiffness
     * parameter of the Coulomb friction model, zero when it is absent, which
     * is only meaningful for the `PrimalDualActiveSet` friction resolution
     * method, where it is required
     * \see getFrictionMethod and getFrictionCoefficient
     */
    [[nodiscard]] real getTangentialStiffness() const noexcept {
      return tangential_stiffness;
    }
    /*!
     * \brief get the treatment of the tangential multipliers selected by the
     * TangentialMultiplier parameter of the Coulomb friction model
     * \return `Eliminated` by default: the tangential multipliers of the
     * slipping nodes are eliminated from the equilibrium of the
     * `SemiSmoothNewton` friction resolution method; `Prescribed`: their rows
     * are replaced by Dirichlet rows on the multiplier increments, whose
     * targets are refreshed from the normal multipliers at each Newton
     * iteration
     * \see getFrictionMethod
     */
    [[nodiscard]] const std::string& getFrictionTangentialMultiplier()
        const noexcept {
      return friction_tangential_multiplier;
    }
    /*!
     * \brief get the penalty strategy of the AugmentedLagrangian friction
     * resolution method
     * \return the strategy selected by the PenaltyStrategy parameter of the
     * Coulomb friction model, `Adaptive` by default: `Adaptive` samples the
     * contact penalty parameters from the contact compliance with the
     * stick/slip partition lagged between the outer updates; `FixedFactor`
     * fixes them at the penalty factor times the element stiffness estimates
     * with the live semismooth-Newton partition
     * \see getFrictionMethod
     */
    [[nodiscard]] const std::string& getPenaltyStrategy() const noexcept {
      return friction_penalty_strategy;
    }
    /*!
     * \brief get the penalty factor of the AugmentedLagrangian friction
     * resolution method
     * \return the factor selected by the PenaltyFactor parameter of the
     * Coulomb friction model, zero when it is absent, which is required when
     * the PenaltyStrategy is `FixedFactor`
     * \see getFrictionMethod and getPenaltyStrategy
     */
    [[nodiscard]] real getPenaltyFactor() const noexcept {
      return penalty_factor;
    }
    /*!
     * \brief get the fixed-point acceleration of the outer iteration of the
     * AugmentedLagrangian friction resolution method
     * \return the acceleration selected by the Acceleration parameter of the
     * Coulomb friction model, `UAnderson` by default: `UAnderson` and
     * `CrossSecant` extrapolate the sequence of lagged reactions toward the
     * fixed point of the outer Uzawa iteration, `None` disables it
     * \see getFrictionMethod
     */
    [[nodiscard]] const std::string& getAcceleration() const noexcept {
      return friction_acceleration;
    }
    /*!
     * \brief get the relative tolerance on the motion of the lagged reaction
     * of the outer Uzawa iteration of the AugmentedLagrangian friction
     * resolution method
     * \return the tolerance selected by the UzawaTolerance parameter of the
     * Coulomb friction model, 1e-9 by default
     * \see getFrictionMethod
     */
    [[nodiscard]] real getUzawaTolerance() const noexcept {
      return uzawa_tolerance;
    }
    /*!
     * \brief returns true if the slipping nodes prescribe the multipliers of
     * their tangential rows
     * \return false by default; true for the `FixedMultiplier` friction
     * resolution method and for the `SemiSmoothNewton` method with the
     * `Prescribed` treatment of the tangential multipliers
     */
    [[nodiscard]] bool prescribesSlipMultipliers() const noexcept override {
      return friction_method == "FixedMultiplier" ||
             (friction_method == "SemiSmoothNewton" &&
              friction_tangential_multiplier == "Prescribed");
    }
    /*!
     * \brief collect the degrees of freedom on which the contact constraint
     * applies a contribution that is not carried by an exposed row
     * \param[out] dofs: degrees of freedom on which the constraint acts
     * beyond its exposed rows
     * \note only the AugmentedLagrangian friction resolution method exposes
     * no row: it applies the contact reaction as an external load on the
     * degrees of freedom of all the candidate rows, which are collected
     * here. The other friction resolution methods (and the frictionless
     * contact) expose the rows carrying their contribution, which are
     * covered by the check performed on the exposed rows
     */
    void getContactDofs(mfem::Array<int>& dofs) const noexcept override;
    //! \brief destructor
    ~RigidBodyUnilateralContact() override;

   private:
    /*!
     * \brief build the candidate rows from the rigid body outer surface: the
     * normal of each row is the normal of the rigid body outer surface at the
     * associated node, oriented as documented and scaled by the boundary
     * element scale of the node
     * \throws std::runtime_error if the gradient of the surface vanishes or
     * if it is orthogonal to the boundary normal at one of the constrained
     * nodes
     */
    void buildCandidateRows();
    /*!
     * \brief return true if the tangential rows locking the tangential
     * displacement of the candidate row are exposed: for the FrictionForce
     * method they are exposed while the node sticks, and for the
     * FixedMultiplier method they are exposed for every non shared active
     * node, the multiplier of the slipping nodes being prescribed
     */
    [[nodiscard]] bool exposesTangentialRows(int r) const noexcept;
    /*!
     * \brief compute the shared state of each candidate row: a contacted
     * node is shared when it belongs to a boundary element whose attribute
     * is not the attribute of the contacted boundaries, as the tangential
     * degree of freedom of such a node is prescribed by another constraint
     * \param[in] fed: finite element discretization
     */
    void computeSharedRows(const FiniteElementDiscretization& fed);
    /*!
     * \brief compute the scaled gap `-h_i sigma_i f(x_i, t) /
     * |grad f(x_i, t)|` of each candidate row
     * \param[in] t: time at the end of the time step
     * \throws std::runtime_error if the evaluation of the surface or of its
     * derivatives fails
     */
    void computeRowGaps(const real t);
    /*!
     * \brief rebuild the exposed constraint data (matrix, row starts and
     * right-hand side) from the active set
     */
    void rebuildExposedData() noexcept;
    /*!
     * \brief build the orthonormal tangents of the friction plane at each
     * contacted node and initialize the friction states: the tangents span
     * the plane orthogonal to the contact normal and the stick state, the
     * saturated friction force and the slip direction of each node
     */
    void buildTangents();
    /*!
     * \brief build the orthonormal tangent of the friction plane at the node
     * associated with a candidate row, from its contact normal
     * \param[in] r: index of the candidate row
     */
    void buildRowTangent(int r);
    /*!
     * \brief refresh the contact normals, the candidate rows and the tangents
     * from the surface derivatives at the end of the time step
     * \param[in] t: time at the end of the time step
     * \note this method is called at the beginning of each time step when the
     * shape of the rigid body or the derivatives of its outer surface depend
     * on time: the normals, the candidate rows and the tangents are rebuilt
     * only when the refreshed normals differ from the current ones, so that a
     * surface whose derivatives do not depend on time leaves the constraint
     * data untouched. The active set and the friction states are preserved
     * \throws std::runtime_error if the gradient of `f` vanishes at one of
     * the constrained nodes or is orthogonal to the boundary normal at one of
     * the constrained nodes
     */
    void refreshSurfaceNormals(const real t);
    /*!
     * \brief refresh the right-hand side of the exposed constraints from the
     * gaps of the active rows
     */
    void fillExposedRHS() noexcept;
    //! \brief identifiers of the contacted boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief block structure of the candidate rows
    mfem::Array<int> candidate_row_starts;
    //! \brief spatial dimension of the mesh
    size_type mesh_dimension;
    //! \brief number of true degrees of freedom of the finite element space
    size_type true_vsize;
    //! \brief scale factor of each candidate row, i.e. the norm of the
    //! boundary normal row built by mfem::BuildNormalConstraints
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
    //! \brief unit normal of the rigid body outer surface at the node
    //! associated with each candidate row, ordered by component; it defines
    //! the contact normal, hence the tangential plane of the friction
    std::vector<mfem::Vector> row_contact_normals;
    //! \brief candidate row of each exposed row, ordered as the exposed
    //! constraint matrix; it maps the multipliers of the exposed rows back to
    //! the contacted nodes, see rebuildExposedData
    std::vector<int> exposed_candidate_rows;
    //! \brief the candidate constraint matrix, holding one row per contacted
    //! node; empty until the rigid body outer surface is defined
    std::unique_ptr<mfem::SparseMatrix> candidate_matrix;
    //! \brief scaled gap of each candidate row, at the time at the end of the
    //! last time step
    std::vector<real> row_gaps;
    //! \brief orientation factor `sigma_i` of each candidate row
    std::vector<real> row_sigmas;
    //! \brief one boolean per candidate row: 1 if the contacted node is
    //! shared with a boundary element whose attribute is not the attribute
    //! of the contacted boundaries: the tangential degree of freedom of such
    //! a node is prescribed by another constraint, hence the tangential rows
    //! locking it are not exposed, see updateActiveSet
    std::vector<char> row_shared;
    //! \brief the active set, one boolean per candidate row
    std::vector<char> active_rows;
    //! \brief orthonormal tangents of the friction plane at the node
    //! associated with each candidate row, ordered by component:
    //! mesh_dimension - 1 tangents per node, spanning the plane orthogonal
    //! to the contact normal
    std::vector<std::vector<mfem::Vector>> row_tangents;
    //! \brief stick state of each candidate row: 1 if the contacted node
    //! sticks, i.e. its tangential displacement is locked by the tangential
    //! rows exposed along with its normal row, only meaningful for the
    //! FrictionForce friction resolution method
    std::vector<char> sticking_rows;
    //! \brief one boolean per candidate row: 1 if the contacted node came to
    //! rest during the last update of the friction state, i.e. its tangential
    //! slip increment vanishes: a slipping node at rest is a re-stick
    //! candidate for the elastic predictor trial, whereas a slipping node
    //! that is still moving is not, see prepareFrictionTrial
    std::vector<char> row_at_rest;
    //! \brief tangential displacement locked by the tangential rows of each
    //! candidate row, one component per tangent: the tangential displacement
    //! of the contacted node when it entered the stick state
    std::vector<std::vector<real>> row_stick_locks;
    //! \brief true when the shape of the rigid body and the derivatives of
    //! its outer surface do not depend on time: the contact normals are then
    //! frozen at their initial evaluation, which is exact; else they are
    //! refreshed at the beginning of each time step, see
    //! refreshSurfaceNormals
    bool surface_shape_is_fixed{false};
    //! \brief true from the preparation of the elastic predictor trial
    //! resolving the re-stick of the slipping nodes until its resolution:
    //! while it is true, the tangential rows of the probed nodes are exposed
    //! with the trial lock, see prepareFrictionTrial
    bool trial_is_prepared{false};
    //! \brief candidate rows tied by the elastic predictor trial, ordered as
    //! prepared: they are slipping by construction, since only the slipping
    //! nodes are probed, see prepareFrictionTrial
    std::vector<int> trial_rows;
    //! \brief one boolean per candidate row: 1 if the node has been probed by
    //! the re-stick trial during the current time step: a probed node is not
    //! probed again within the time step, which prevents the period-2
    //! oscillation of a marginal node which the trial sticks again and the
    //! bound test releases, see resetFrictionReStickProbes
    std::vector<char> row_restick_probed;
    //! \brief prescribed multiplier of each tangential row of each candidate
    //! row, one component per tangent: the saturated friction traction
    //! conjugate to the tangential rows of the slipping nodes of the
    //! FixedMultiplier friction resolution method
    std::vector<std::vector<real>> row_friction_targets;
    //! \brief saturated friction force applied to the slipping nodes, lagged
    //! across the internal solves: it is the friction coefficient times the
    //! normal force supported by the node, applied along the slip direction
    //! recorded at the last update of the friction state, one component per
    //! degree of freedom of the node
    std::vector<mfem::Vector> row_friction_forces;
    //! \brief slip direction recorded at the last update of the friction
    //! state of each candidate row: it is the slip direction of the node, or
    //! the direction of the tangential reaction when the node entered the
    //! slip state with a vanishing slip
    std::vector<mfem::Vector> row_slip_directions;
    //! \brief plastic slip accumulated by each candidate row, one component
    //! per degree of freedom of the node: the permanent part of the tangential
    //! slip in the elastic-plastic predictor of the PrimalDualActiveSet
    //! friction resolution method. The elastic slip is the total tangential
    //! slip minus this plastic slip, and the friction force is the smooth cone
    //! of the elastic slip scaled by the Coulomb bound
    std::vector<mfem::Vector> row_plastic_slip;
    //! \brief plastic slip computed by the last update of the friction state
    //! of each candidate row, pending the commit at the end of the time step:
    //! in the elastic-plastic predictor of the PrimalDualActiveSet friction
    //! resolution method the plastic slip is frozen during the internal solves
    //! of a time step, so that the friction force law is the radial return
    //! from the plastic slip at the beginning of the step, and the pending
    //! plastic slip is committed to row_plastic_slip once the active-set loop
    //! has stabilized
    std::vector<mfem::Vector> row_pending_plastic_slip;
    //! \brief contact reaction of each candidate row of the
    //! AugmentedLagrangian friction resolution method, one component per
    //! degree of freedom of the node: the residual-conjugate contact force
    //! applied as an external load, resolved by the Uzawa iteration of the
    //! method. The reaction is warm started across the time steps, as it
    //! carries the friction history: a sticking node keeps its reaction and a
    //! detached node relaxes to zero through the no contact case of the
    //! cone projection
    std::vector<mfem::Vector> row_al_reactions;
    //! \brief contact reaction of each candidate row at the previous update
    //! of the friction state: the difference with the current reaction and
    //! the penetration difference measured across two updates sample the
    //! contact compliance, see the adaptive penalty parameters
    std::vector<mfem::Vector> row_al_previous_reactions;
    //! \brief penetration of each candidate row at the previous update of
    //! the friction state: with the previous reaction it samples the contact
    //! compliance, see the adaptive penalty parameters
    std::vector<real> row_al_previous_penetration;
    //! \brief tangential slip increment of each candidate row at the previous
    //! update of the friction state: with the previous reaction it samples the
    //! tangential contact compliance. The sample is a difference on both
    //! sides: the slip increment itself is not a sample, as it carries the
    //! driving term of the resolution (the structural tangential motion at
    //! zero reaction), which dominates the reaction-induced part for a
    //! sticking node and biases the sample negative, see updateFrictionState
    std::vector<mfem::Vector> row_al_previous_slips;
    //! \brief frozen stick/slip branch of each candidate row of the
    //! AugmentedLagrangian friction resolution method: the tangential
    //! partition is evaluated at the solution of the last update of the
    //! friction state and frozen during the internal solves, so that the
    //! internal Newton iteration sees a smooth traction (the branch switches
    //! of the generalized Jacobian are not stabilized against the elastic
    //! coupling at the marginal stick/slip front: they lock the iteration
    //! into a period-2). The frozen branch is refreshed by the outer update,
    //! which evaluates the live return mapping: at the fixed point the frozen
    //! branch and the live branch agree, hence the solution is exact. The
    //! normal clamp is not frozen (it does not chatter: no candidate row
    //! switches the open/active state at the front)
    std::vector<char> row_al_frozen_branch;
    //! \brief normal penalty parameter of each candidate row of the
    //! AugmentedLagrangian friction resolution method: the Uzawa parameter of
    //! the normal contact update. It is adaptive: the contact compliance is
    //! sampled from the reaction and penetration differences measured across
    //! two updates of the friction state and the parameter is set to the
    //! inverse of the sampled compliance, clamped by the normal estimate of
    //! the contact stiffness, see updateContactStiffnessEstimates. The
    //! condensed contact stiffness seen through the constraint is the
    //! relevant scale of the Uzawa iteration, and it is strictly smaller than
    //! the diagonal estimate of the jacobian: a fixed diagonal parameter
    //! overshoots the convergence window on refined meshes
    std::vector<real> row_al_normal_penalty;
    //! \brief tangential penalty parameter of each candidate row of the
    //! AugmentedLagrangian friction resolution method: the Uzawa parameter of
    //! the tangential projection, adaptive as the normal penalty parameter,
    //! clamped by the tangential estimate of the contact stiffness
    std::vector<real> row_al_tangential_penalty;
    //! \brief normal estimate of the contact stiffness of each candidate row:
    //! the normal contraction of the diagonal of the jacobian at the node
    //! degrees of freedom. It upper bounds the condensed normal contact
    //! stiffness and it is the initial and ceiling value of the adaptive
    //! normal penalty parameter, see updateContactStiffnessEstimates
    std::vector<real> row_al_normal_stiffness;
    //! \brief tangential estimate of the contact stiffness of each candidate
    //! row: the tangential contraction of the diagonal of the jacobian at the
    //! node degrees of freedom. It upper bounds the condensed tangential
    //! contact stiffness and it is the initial and ceiling value of the
    //! adaptive tangential penalty parameter, see
    //! updateContactStiffnessEstimates
    std::vector<real> row_al_tangential_stiffness;
    //! \brief normal row exposed for each candidate row, or -1 if the
    //! candidate row is not exposed, ordered as the candidate rows: it maps
    //! the contacted nodes to the normal row of the exposed constraint
    //! matrix, see rebuildExposedData
    std::vector<int> exposed_normal_rows;
    //! \brief index of the first exposed tangential row of each candidate
    //! row, or -1 if the candidate row exposes no tangential row
    std::vector<int> row_first_tangent_row;
    //! \brief the outer surface of the rigid body, as a function of the
    //! coordinates of the boundary node and of the time, if defined
    std::function<real(const mfem::Vector&, const real)> surface_function;
    //! \brief components of the gradient of the outer surface of the rigid
    //! body, ordered by component, if defined
    std::vector<std::function<real(const mfem::Vector&, const real)>>
        surface_gradient;
    //! \brief the exposed constraint matrix, holding the rows of the active set
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief block structure of the exposed constraint matrix
    mfem::Array<int> row_starts;
    //! \brief right-hand side of the exposed constraints
    mfem::Vector constraint_rhs;
    //! \brief work vector used to compute the gaps `h_i n_r,i . u_i`
    mutable mfem::Vector gap_work;
    //! \brief name of the friction model, the empty string when the contact
    //! is frictionless
    std::string friction_model;
    //! \brief friction coefficient, zero when the contact is frictionless
    real friction_coefficient = 0.0;
    //! \brief name of the friction resolution method selected by the Method
    //! parameter of the Coulomb friction model, `FrictionForce` by default
    std::string friction_method = "FrictionForce";
    //! \brief resolution phases of the PrimalDualActiveSet friction
    //! resolution method: the elastic-plastic predictor runs first, as an
    //! initializer of the friction state, until the friction force reaches a
    //! fixed point, then the primal-dual active-set refinement takes over and
    //! resolves the friction active set with the eliminated tangential rows
    //! of the sticking nodes and the saturated friction force of the slipping
    //! nodes. The phase persists across the time steps, so that the
    //! refinement of a step is warm started from the state of the previous
    //! step. Only meaningful for the `PrimalDualActiveSet` friction
    //! resolution method
    enum class FrictionResolutionPhase { Predictor, Refinement };
    //! \brief current resolution phase of the PrimalDualActiveSet friction
    //! resolution method, the predictor by default
    FrictionResolutionPhase friction_resolution_phase{
        FrictionResolutionPhase::Predictor};
    //! \brief number of active unilateral rows at the last update of the
    //! friction state of the elastic-plastic predictor: the predictor switches
    //! to the refinement phase only when this number has settled, so that the
    //! refinement is never initialized from a state whose multipliers do not
    //! reflect the active set yet, the multipliers of an internal solve
    //! running on the row layout of the previous update
    int predictor_active_row_count{0};
    //! \brief displacement of each candidate row at the last update of the
    //! friction state: in the refinement phase of the PrimalDualActiveSet
    //! method, a slipping node is a re-stick candidate when its displacement
    //! is stable across the last update, i.e. when it has reached the fixed
    //! point of the active-set iteration -- unlike the slip increment over the
    //! time step of the other methods, which does not vanish for a node which
    //! moved during the step and settled since
    std::vector<mfem::Vector> row_previous_displacements;
    //! \brief treatment of the tangential multipliers of the slipping nodes
    //! selected by the TangentialMultiplier parameter of the Coulomb friction
    //! model, `Eliminated` by default; only meaningful for the
    //! `SemiSmoothNewton` friction resolution method
    std::string friction_tangential_multiplier = "Eliminated";
    //! \brief regularization parameter of the Coulomb friction model, selected
    //! by the Regularization parameter, zero when absent; only meaningful for
    //! the `Regularized` friction resolution method, where it is required
    real regularization = 0.0;
    //! \brief tangential contact stiffness of the Coulomb friction model,
    //! selected by the TangentialStiffness parameter, zero when absent; only
    //! meaningful for the `PrimalDualActiveSet` friction resolution method,
    //! where it is required: the tangential interface of its elastic-plastic
    //! predictor is an elastic spring of this stiffness yielding at the
    //! Coulomb bound, the friction force being the smooth cone of the elastic
    //! slip scaled by the bound
    real tangential_stiffness = 0.0;
    //! \brief penalty strategy of the AugmentedLagrangian friction resolution
    //! method, selected by the PenaltyStrategy parameter of the Coulomb
    //! friction model, `Adaptive` by default: the contact penalty parameters
    //! are sampled from the contact compliance across the updates of the
    //! friction state (adaptive secant), with the stick/slip partition lagged
    //! between the outer updates; `FixedFactor`: the penalty parameters are
    //! fixed at the PenaltyFactor times the element stiffness estimates, with
    //! the live semismooth-Newton partition of the bibliography. Only
    //! meaningful for the `AugmentedLagrangian` friction resolution method
    std::string friction_penalty_strategy = "Adaptive";
    //! \brief penalty factor of the AugmentedLagrangian friction resolution
    //! method, selected by the PenaltyFactor parameter of the Coulomb friction
    //! model, zero when it is absent: the contact penalty parameters are this
    //! factor times the element stiffness estimates of the contact rows. It is
    //! required when the PenaltyStrategy is `FixedFactor`
    real penalty_factor = 0.0;
    //! \brief fixed-point acceleration of the outer iteration of the
    //! AugmentedLagrangian friction resolution method, selected by the
    //! Acceleration parameter of the Coulomb friction model, `UAnderson` by
    //! default: the outer Uzawa iteration on the lagged reaction converges
    //! geometrically and slowly at the marginal friction front; `UAnderson`
    //! (the default) and `CrossSecant` extrapolate the sequence of lagged
    //! reactions toward its fixed point, cutting the number of external
    //! solves, and `None` disables the acceleration. Only meaningful for the
    //! `AugmentedLagrangian` friction resolution method
    std::string friction_acceleration = "UAnderson";
    //! \brief the fixed-point acceleration algorithm selected by the
    //! Acceleration parameter, null when no acceleration is selected
    std::unique_ptr<AccelerationAlgorithm> acceleration;
    //! \brief one-based index of the current outer update of the friction
    //! state within the time step: it drives the acceleration trigger and is
    //! reset at the beginning of each time step
    size_type al_outer_iteration = 0;
    //! \brief relative tolerance on the motion of the lagged reaction of the
    //! outer Uzawa iteration of the AugmentedLagrangian friction resolution
    //! method, selected by the UzawaTolerance parameter of the Coulomb friction
    //! model, 1e-9 by default: the active-set loop iterates while the lagged
    //! reaction moves by more than this fraction of its magnitude, so that the
    //! Uzawa iteration converges to the fixed point where the gap is exactly
    //! closed and the reaction is stationary. Only meaningful for the
    //! `AugmentedLagrangian` friction resolution method
    real uzawa_tolerance = 1e-9;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_RIGIDBODYUNILATERALCONTACT_HXX */