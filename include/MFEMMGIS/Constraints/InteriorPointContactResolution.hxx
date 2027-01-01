/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactResolution.hxx
 * \brief  This file declares the `InteriorPointContactResolution` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTRESOLUTION_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTRESOLUTION_HXX

#include <cstddef>
#include <functional>
#include <string>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"

namespace mfem {
  // forward declaration: the linear solver is passed by reference
  class Solver;
}  // namespace mfem

namespace mfem_mgis {

  /*!
   * \brief characteristic values of a linearized contact problem
   *
   * The starting point and the tolerance of `InteriorPointContact::solve` are
   * absolute, and its stopping test compares forces, lengths and products of
   * both: the problem is solved in a dimensionless form.
   *
   * - The characteristic stiffness is the largest diagonal term of the tangent
   *   on the degrees of freedom of the contact nodes. The barrier of the
   *   starting point is then as stiff as the structure, which is required if
   *   the structure is unstable without the contact.
   * - The characteristic length is the largest of the penetrations, of the
   *   slips, of the tenth of the gaps and of the displacements which balance
   *   the residual.
   * - The equations of the degrees of freedom which are stiffer than the
   *   contact nodes are divided by their own stiffness.
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactScaling {
    /*!
     * \brief constructor
     * \param[in] diagonal: diagonal of the tangent
     * \param[in] B_t: contact rows
     * \param[in] res: residual without the contact forces
     * \param[in] w_t: gaps and slips, see
     * `RigidBodyUnilateralContact::buildInteriorPointContactRows`
     * \param[in] d: dimension of the cones
     * \param[in] maximum: function which returns the largest value over the
     * processes
     */
    InteriorPointContactScaling(
        const mfem::Vector& diagonal,
        const mfem::SparseMatrix& B_t,
        const mfem::Vector& res,
        const mfem::Vector& w_t,
        const int d,
        const std::function<real(const real)>& maximum =
            [](const real v) noexcept { return v; });
    //! \return the characteristic stiffness, by which the tangent is divided
    [[nodiscard]] real getStiffness() const noexcept;
    /*!
     * \return the factors by which the rows and the columns of the tangent
     * are multiplied. They are equal to one on the degrees of freedom of the
     * contact nodes: the contact rows are not modified
     */
    [[nodiscard]] const mfem::Vector& getFactors() const noexcept;
    /*!
     * \return the magnitude of the products of the dimensionless reactions and
     * of the dimensionless kinematic vectors. It is lower than one if the
     * characteristic length is a gap or a slip which is larger than the
     * displacements associated with the contact forces
     */
    [[nodiscard]] real getComplementarity() const noexcept;
    /*!
     * \brief make the right hand sides of the problem dimensionless
     * \param[in, out] res: residual without the contact forces
     * \param[in, out] w_t: gaps and slips
     */
    void scale(mfem::Vector& res, mfem::Vector& w_t) const;
    /*!
     * \brief give back their units to the results of the driver
     * \param[in, out] result: result of the driver
     */
    void unscale(InteriorPointContact::Result& result) const;

   private:
    //! \brief characteristic stiffness
    real stiffness = 1;
    //! \brief characteristic length
    real length = 1;
    //! \brief magnitude of the products, see `getComplementarity`
    real complementarity = 1;
    //! \brief factors, see `getFactors`
    mfem::Vector factors;
  };  // end of struct InteriorPointContactScaling

  /*!
   * \brief the candidate nodes of the interior point contact resolution,
   * merged over the contact constraints of the problem
   *
   * The contact-friction SOCCP is a product of Lorentz cones, one family per
   * candidate node: k rigid bodies resolved by the interior point contact
   * resolution are k cone families coupled only through the structural
   * tangent (issue #627). The candidate nodes of all the constraints are
   * concatenated in this object, in the constraint order, and the friction
   * coefficient of each constraint scales the tangential rows of its nodes:
   * the barrier is additive and its Hessian is block diagonal per node, so
   * the Mehrotra driver runs on the merged problem. The records carry the
   * bookkeeping of the constraints: the offset of each constraint in the
   * merged arrays, the candidate row of each of its nodes and the rows whose
   * normal displacement is imposed, for the mapping back of the resolved
   * forces. The resolution reads the node arrays only; the records are read
   * by the constraints when they scatter the resolved forces back
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactCandidates {
    /*!
     * \brief the candidate record of one contact constraint
     */
    struct Record {
      //! offset of the constraint in the merged arrays
      std::size_t offset = 0;
      /*!
       * \brief the candidate row of each node of the constraint, in the
       * merged order: the resolved forces are compacted (some rows are
       * withheld), and they are scattered back to the candidate layout for
       * the residual contribution
       */
      std::vector<int> row_of;
      //! the candidate rows whose normal displacement is imposed
      std::vector<int> imposed_rows;
    };
    //! unit contact normal of each candidate node, pointing from the
    //! structure into the rigid body
    std::vector<mfem::Vector> normals;
    //! degrees of freedom of each candidate node, ordered by component
    std::vector<std::vector<int>> node_dofs;
    //! gap of each candidate node at the current estimate (the clearance,
    //! positive when open)
    std::vector<real> gaps;
    //! slip of each candidate node, the tangential displacement since the
    //! beginning of the time step in the physical space
    std::vector<mfem::Vector> slips;
    //! friction coefficient of each candidate node
    std::vector<real> mus;
    //! the records of the contributing constraints, in the merged order
    std::vector<Record> records;
  };  // end of struct InteriorPointContactCandidates

  /*!
   * \brief the resolution of the contact-friction SOCCP at a Newton iterate:
   * rows, Mehrotra path following and mapping back to contact forces and a
   * displacement correction
   *
   * This class composes the pieces of the interior point resolution of the
   * contact-friction problem (issue #599, phase 2):
   *
   * - the rescaled contact rows and the gap-driven kinematic term
   *   `RigidBodyUnilateralContact::buildInteriorPointContactRows`
   *   (`B_t`, `w_t = (g_i, mu_i sigma_i^k . t_j)`, the RR-7727
   *   construction),
   * - the dimensionless form of the problem, `InteriorPointContactScaling`,
   * - the Mehrotra path following `InteriorPointContact::solve` on the sparse
   *   coupled system `InteriorPointContactExtendedModel` (the contact states
   *   emerge from the path: take-off, sticking, sliding),
   *
   * and maps the reactions back: the normal forces `P_i = rt_i0` (the
   * compression, physical units), the friction forces `T_ij = mu_i rt_ij`
   * in the tangent basis of the rows (physical units) and the contact action
   * of the body on the structure `load = B_t^T rt` (the normal part pushes
   * the node away from the body, the friction part is opposite to the
   * slip). The displacement correction `du` of the linearized problem is
   * added to the current estimate.
   *
   * The structural tangent `A` is the free tangent at the current iterate
   * (the Jacobian of the equilibrium without the contact rows imposed and
   * without the friction loads, lifted by the essential degrees of freedom)
   * and `res` the structural residual without the contact loads, in the
   * solver convention (`r = f_int - f_ext - F_contact`, hence `res =
   * f_int - f_ext` here): the equilibrium of the linearized problem reads
   * `A du - B_t^T rt = -res`. The kinematics of the same system reproduces
   * the clearance `g_i - n.du` and the slip `sigma_i + t.du` at the
   * corrected displacement (section 3.5 of the specification).
   *
   * \see InteriorPointContact, InteriorPointContactExtendedModel,
   * RigidBodyUnilateralContact
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactResolution {
    /*!
     * \brief the result of the resolution
     */
    struct Result {
      /// \brief the displacement correction, added to the current estimate of
      /// the displacements; empty on failure
      mfem::Vector du;
      /// \brief the reactions of the driver, flat, one block of `d` entries
      /// per contact node, in the rescaled variables; empty on failure
      mfem::Vector rt;
      /// \brief the normal forces, one per contact node (the compression,
      /// physical units: `rt_i0`); empty on failure
      mfem::Vector P;
      /// \brief the friction forces, `n (d - 1)` entries, in the tangent
      /// basis of the rows (physical units: `mu rt_iT`); empty on failure
      mfem::Vector T;
      /// \brief the contact action of the body on the structure,
      /// `B_t^T rt`, `N` entries; empty on failure
      mfem::Vector load;
      /// \brief the result of the driver (convergence, iteration count,
      /// residual, trace)
      InteriorPointContact::Result driver;
      /// \brief the characteristic stiffness of the contact nodes, see
      /// `InteriorPointContactScaling`. It is null without contact node
      real stiffness = 0;
      /// \brief the failure reason, empty if the resolution succeeded
      std::string failure;
    };  // end of struct Result

    /*!
     * \brief resolve the contact-friction problem at a Newton iterate
     * \param[in, out] ctx: execution context
     * \param[in] ls: linear solver for the structural tangent `A`, only used
     * without candidate node
     * \param[in] A: the free structural tangent at the current iterate,
     * `N x N`. It may be singular or not positive definite, if the structure
     * is held by the contact
     * \param[in] res: the structural residual without the contact loads,
     * `N` entries, solver convention (`f_int - f_ext`)
     * \param[in] d: cone dimension: mesh_dimension for a contact with
     * friction, 1 in the frictionless limit
     * \param[in] mu: friction coefficient
     * \param[in] normals: unit contact normal of each candidate node,
     * pointing from the structure into the rigid body
     * \param[in] node_dofs: degrees of freedom of each candidate node,
     * ordered by component
     * \param[in] gaps: gap of each candidate node at the current estimate
     * (the clearance, positive when open)
     * \param[in] slips: slip of each candidate node, the tangential
     * displacement since the beginning of the time step in the physical
     * space
     * \param[in] tol: tolerance of the stopping test of the driver
     * (equation (38) of the paper)
     * \param[in] params: the Mehrotra heuristics
     * \param[in] track: record the iteration trace of the driver
     * \param[in] max_iter: maximum number of driver iterations
     * \return the result: the reactions, the forces, the contact load and
     * the displacement correction; on failure the outputs are empty and
     * `failure` carries the reason
     *
     * A vanishing candidate set is not a failure: there is no contact row,
     * the resolution reduces to the free equilibrium correction
     * `du = -A^-1 res`.
     */
    [[nodiscard]] static Result solve(
        Context& ctx,
        mfem::Solver& ls,
        const mfem::SparseMatrix& A,
        const mfem::Vector& res,
        const int d,
        const real mu,
        const std::vector<mfem::Vector>& normals,
        const std::vector<std::vector<int>>& node_dofs,
        const std::vector<real>& gaps,
        const std::vector<mfem::Vector>& slips,
        const real tol,
        const InteriorPointContact::Parameters& params = {},
        const bool track = false,
        const std::size_t max_iter = 300);
    /*!
     * \brief solve the contact-friction problems of several contact
     * constraints merged into one SOCCP, at a Newton iterate
     *
     * The candidate nodes of all the interior point contact constraints form
     * one product of Lorentz cones, coupled only through the structural
     * tangent (issue #627): the rows are concatenated, the friction
     * coefficient of each candidate node scaling its tangential rows, and
     * the driver runs on the merged problem. The structural tangent is
     * dispatched inside this method between the sparse matrix (sequential
     * computations) and the hypre parallel matrix (parallel computations),
     * where the condensation and the coupled system are used, see
     * `solveCondensedProblem` and `InteriorPointContactParallelModel`
     * \param[in, out] ctx: execution context
     * \param[in] ls: linear solver for the structural tangent `A`, only used
     * without candidate node, or in parallel computations without `MUMPS`
     * \param[in] A: the free structural tangent at the current iterate,
     * primary space: a sparse matrix in sequential computations, a hypre
     * parallel matrix in parallel computations. It may be singular or not
     * positive definite, if the structure is held by the contact
     * \param[in] res_primary: the structural residual without the contact
     * loads, primary space, solver convention (`f_int - f_ext`)
     * \param[in] primary_dofs: primary degrees of freedom of the problem,
     * used by the parallel coupled system
     * \param[in] d: cone dimension, common to all the constraints:
     * mesh_dimension for a contact with friction, 1 in the frictionless
     * limit
     * \param[in] tol: tolerance of the stopping test of the driver
     * (equation (38) of the paper)
     * \param[in] candidates: the merged candidate nodes and the records of
     * the constraints: only the node arrays are read here, the records are
     * the bookkeeping of the constraints
     * \param[in] params: the Mehrotra heuristics
     * \param[in] track: record the iteration trace of the driver
     * \param[in] max_iter: maximum number of driver iterations
     * \return the result: the reactions, the forces, the contact load and
     * the displacement correction; on failure the outputs are empty and
     * `failure` carries the reason
     *
     * A vanishing candidate set is not a failure: there is no contact row,
     * the resolution reduces to the free equilibrium correction
     * `du = -A^-1 res`.
     */
    [[nodiscard]] static Result solve(
        Context& ctx,
        mfem::Solver& ls,
        const mfem::Operator& A,
        const mfem::Vector& res_primary,
        const std::vector<int>& primary_dofs,
        const int d,
        const real tol,
        const InteriorPointContactCandidates& candidates,
        const InteriorPointContact::Parameters& params = {},
        const bool track = false,
        const std::size_t max_iter = 300);
    /*!
     * \brief run the driver from several starting points, until one of them
     * leads to the solution
     *
     * If the tangent is not positive definite, no starting point suits every
     * problem: a path which starts too close to the solution is stopped by the
     * boundary of the cones, and the barrier of a path which starts too far
     * from it may not be stiff enough.
     * \param[in, out] ctx: execution context
     * \param[in] model: dimensionless linear model
     * \param[in] n: number of contact nodes
     * \param[in] d: dimension of the cones
     * \param[in] tol: tolerance of the stopping test
     * \param[in] params: parameters of the driver
     * \param[in] track: record the iteration trace
     * \param[in] max_iter: maximum number of iterations, for all the starting
     * points
     * \return the result of the first starting point which leads to the
     * solution, or the one of the last starting point
     */
    [[nodiscard]] static InteriorPointContact::Result
    solveFromSeveralStartingPoints(
        Context& ctx,
        const InteriorPointContactModel& model,
        const int n,
        const int d,
        const real tol,
        const InteriorPointContact::Parameters& params,
        const bool track = false,
        const std::size_t max_iter = 300);
#ifdef MFEM_USE_MPI
    /*!
     * \brief solve the problem condensed on the contact nodes, on the first
     * process. The tangent of the structure is only factorized once, see
     * `InteriorPointContactCondensation`
     * \param[in, out] ctx: execution context
     * \param[in] A: dimensionless tangent of the structure
     * \param[in] B_t: contact rows of this process
     * \param[in] res: dimensionless residual without the contact forces
     * \param[in] w_t: dimensionless gaps and slips
     * \param[in] d: dimension of the cones
     * \param[in] tol: tolerance of the stopping test
     * \param[in] params: parameters of the driver
     * \param[in] track: record the iteration trace, on the first process
     * \param[in] max_iter: maximum number of iterations
     * \param[out] result: result of the driver
     * \return true if the problem is solved. Otherwise, the coupled system must
     * be used: the problem can't be condensed, its condensation is not useful,
     * or the iterations did not converge, which may be due to the round-off
     * errors of the condensation if the tolerance is tight
     */
    [[nodiscard]] static bool solveCondensedProblem(
        Context& ctx,
        const mfem::HypreParMatrix& A,
        const mfem::SparseMatrix& B_t,
        const mfem::Vector& res,
        const mfem::Vector& w_t,
        const int d,
        const real tol,
        const InteriorPointContact::Parameters& params,
        const bool track,
        const std::size_t max_iter,
        InteriorPointContact::Result& result);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief compute the contact forces and the displacement correction from
     * the result of the driver
     * \param[in, out] result: result, whose driver has converged
     * \param[in] B_t: contact rows
     * \param[in] d: dimension of the cones
     * \param[in] mu: friction coefficient
     */
    static void mapBack(Result& result,
                        const mfem::SparseMatrix& B_t,
                        const int d,
                        const real mu);
    /*!
     * \brief compute the contact forces and the displacement correction from
     * the result of the driver, the friction coefficient being that of each
     * candidate node (the merged resolution of several contact constraints,
     * issue #627)
     * \param[in, out] result: result, whose driver has converged
     * \param[in] B_t: contact rows
     * \param[in] d: dimension of the cones
     * \param[in] mus: friction coefficient of each candidate node
     */
    static void mapBack(Result& result,
                        const mfem::SparseMatrix& B_t,
                        const int d,
                        const std::vector<real>& mus);
    //! \brief destructor
    ~InteriorPointContactResolution() = default;
  };  // end of struct InteriorPointContactResolution

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTRESOLUTION_HXX */