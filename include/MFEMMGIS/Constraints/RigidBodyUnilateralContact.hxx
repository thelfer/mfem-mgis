/*!
 * \file   include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx
 * \brief  This file declares the `RigidBodyUnilateralContact` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX

#include <functional>
#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"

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
        Context& ctx, const mfem::Vector& row_multipliers,
        const real tolerance) noexcept override;
    bool addFrictionContribution(
        Context& ctx,
        const mfem::Vector& u,
        const mfem::Vector& normal_multipliers,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) noexcept override;
    bool initializeFrictionState(
        Context& ctx,
        const mfem::Vector& u0,
        const std::set<size_type>& handled_dofs) noexcept override;
    bool updateFrictionState(Context& ctx,
                             const mfem::Vector& u,
                             const mfem::Vector& forces,
                             const real force_tolerance,
                             const real slip_tolerance,
                             bool& changed) noexcept override;
    bool getPrescribedMultipliers(Context& ctx,
                                  mfem::Array<int>& rows,
                                  mfem::Vector& targets) noexcept override;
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
     * FixedMultiplier method they are exposed for every active node, the
     * multiplier of the slipping nodes being prescribed
     */
    [[nodiscard]] bool exposesTangentialRows(int r) const noexcept;
    /*!
     * \brief compute the slip of a node, i.e. its tangential displacement
     * since the beginning of the time step
     * \param[in] r: index of the candidate row
     * \param[in] u: current estimate of the solution
     */
    [[nodiscard]] mfem::Vector computeSlip(int r, const mfem::Vector& u) const;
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
    //! \brief the active set, one boolean per candidate row
    std::vector<char> active_rows;
    //! \brief orthonormal tangents of the friction plane at the node
    //! associated with each candidate row, ordered by component:
    //! mesh_dimension - 1 tangents per node, spanning the plane orthogonal
    //! to the contact normal. The tangents which involve a degree of freedom
    //! handled by another constraint or by a Dirichlet boundary condition are
    //! removed, see initializeFrictionState
    std::vector<std::vector<mfem::Vector>> row_tangents;
    //! \brief stick state of each candidate row: 1 if the contacted node
    //! sticks, i.e. its tangential displacement is locked by the tangential
    //! rows exposed along with its normal row, only meaningful for the
    //! FrictionForce friction resolution method
    std::vector<char> sticking_rows;
    //! \brief displacement of the node associated with each candidate row at
    //! the beginning of the time step
    std::vector<mfem::Vector> row_reference_displacements;
    //! \brief true when the shape of the rigid body and the derivatives of
    //! its outer surface do not depend on time: the contact normals are then
    //! frozen at their initial evaluation, which is exact; else they are
    //! refreshed at the beginning of each time step, see
    //! refreshSurfaceNormals
    bool surface_shape_is_fixed{false};
    //! \brief saturated friction force applied to the slipping nodes, lagged
    //! across the internal solves: it is the friction coefficient times the
    //! normal force supported by the node, applied along the slip direction
    //! recorded at the last update of the friction state, one component per
    //! degree of freedom of the node
    std::vector<mfem::Vector> row_friction_forces;
    //! \brief slip direction recorded at the last update of the friction
    //! state of each candidate row. The friction force acting on the body is
    //! opposite to this direction
    std::vector<mfem::Vector> row_slip_directions;
    //! \brief slip and tangential force of each candidate row, as given by
    //! the last resolution. The slip is empty if the node was not in contact
    std::vector<mfem::Vector> row_slips;
    std::vector<mfem::Vector> row_tangential_forces;
    //! \brief secant stiffness between the slips and the tangential forces,
    //! or 0 if it is not known yet
    real slip_stiffness = 0;
    //! \brief normal row exposed for each candidate row, or -1 if the
    //! candidate row is not exposed, ordered as the candidate rows: it maps
    //! the contacted nodes to the normal row of the exposed constraint
    //! matrix, see rebuildExposedData
    std::vector<int> exposed_normal_rows;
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
    //! \brief regularization parameter of the Coulomb friction model, selected
    //! by the Regularization parameter, zero when absent; only meaningful for
    //! the `Regularized` friction resolution method, where it is required
    real regularization = 0.0;
  };  // end of struct RigidBodyUnilateralContact

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODYUNILATERALCONTACT_HXX */