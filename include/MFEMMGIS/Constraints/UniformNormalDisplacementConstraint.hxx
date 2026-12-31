/*!
 * \file   include/MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx
 * \brief  This file declares the `UniformNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_UNIFORMNORMALDISPLACEMENTCONSTRAINT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_UNIFORMNORMALDISPLACEMENTCONSTRAINT_HXX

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
   * \brief a multi-point constraint imposing a uniform normal displacement on
   * a set of boundaries, the common value being unknown
   *
   * This constraint states that all the normal displacements on the
   * constrained boundaries are equal:
   *
   * `n_i . u_i = c` for all the constrained nodes `i`,
   *
   * where `n_i` is the normal at the constrained node `i` and `c` an unknown
   * scalar resulting from the solution of the problem. It is the counterpart
   * of `ImposedNormalDisplacementConstraint`, where the normal displacement
   * is imposed through a known right-hand side.
   *
   * The constraint is represented by the differences with respect to a
   * reference node (the first constrained node which has a single normal):
   *
   * `n_i . u_i - n_ref . u_ref = 0` for all the constrained nodes `i` other
   * than the reference node,
   *
   * which fits the constraint representation `C u = d` with `d = 0`. The
   * common value `c` is recovered a posteriori as `n_ref . u_ref`, all the
   * constrained nodes giving the same value by construction. The rows of the
   * constraint matrix are built from the rows of `buildNormalConstraints`
   * divided by their norms, so that the enforced quantity is the normal
   * displacement itself, independently of the local scaling factors.
   *
   * The rows of each constrained node form a block, which is handled by the
   * elimination strategy of `ConstrainedNewtonSolver`. All the blocks share the
   * degrees of freedom of the reference node, which are not slaved. Note that
   * the common mode `c` remains in the trial space: the constraint removes the
   * differences between the normal displacements, but not their common value,
   * which is determined by the loads and by the remaining boundary conditions.
   * If nothing determines the common value, the reduced system is singular,
   * like a Neumann problem with a non-balanced load.
   *
   * \warning the sign of the recovered value `c` depends on the orientation
   * of the boundary elements, like for `ImposedNormalDisplacementConstraint`
   * \note in parallel computations, the constrained nodes belong to several
   * processes, and each process has its own reference node. The constraint
   * therefore provides a coarse row, see
   * `AbstractConstraint::getCoarseRow`, through which the
   * `ConstrainedNewtonSolver` nonlinear solver ties together the values taken
   * by the normal displacement at the reference nodes of the different
   * processes
   * \note the vector dimension of the finite element space must be equal to
   * the spatial dimension of the mesh, as required by
   * buildNormalConstraints, which computes the normals with
   * mfem::CalcOrtho; an exception is thrown otherwise
   * \see ImposedNormalDisplacementConstraint
   */
  struct MFEM_MGIS_EXPORT UniformNormalDisplacementConstraint
      : public ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the normal displacement is uniform
     * \warning an exception is thrown if `boundary_attributes` is empty or
     * if one of the identifiers does not correspond to any boundary element
     * of the mesh
     */
    UniformNormalDisplacementConstraint(
        const FiniteElementDiscretization& fed,
        std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries on
     * which the normal displacement is uniform. Integers are interpreted as
     * boundary identifiers and strings as regular expressions selecting
     * boundaries by names. Both parameters are mutually exclusive;
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if no boundary is selected or if one
     * of the selected boundaries does not correspond to any boundary element
     * of the mesh
     * \see ConstraintFactory
     */
    UniformNormalDisplacementConstraint(const FiniteElementDiscretization& fed,
                                        const Parameters& params);
    //! \brief deleted copy constructor
    UniformNormalDisplacementConstraint(
        const UniformNormalDisplacementConstraint&) = delete;
    //! \brief deleted copy assignment operator
    UniformNormalDisplacementConstraint& operator=(
        const UniformNormalDisplacementConstraint&) = delete;
    //! \brief move constructor
    UniformNormalDisplacementConstraint(UniformNormalDisplacementConstraint&&) =
        default;
    //! \brief move assignment operator
    UniformNormalDisplacementConstraint& operator=(
        UniformNormalDisplacementConstraint&&) = default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    /*!
     * \brief get the common normal displacement
     * \param[in] u: true degrees of freedom of the finite element space of
     * the problem to which the constraint is added
     * \return the common normal displacement `c`, i.e. the normal displacement
     * `n_ref . u_ref` at the reference node of the constraint. All the
     * constrained nodes giving the same value when the constraints are
     * satisfied, this value is otherwise an indicator of the constraint
     * violation.
     * \note `u` shall be sized as the width of the constraint matrix
     * \note in parallel computations, this method must be called by all the
     * processes, which all get the common value
     * \note zero is returned if no process has constrained nodes: the uniform
     * normal displacement is then undefined
     */
    [[nodiscard]] real getUniformNormalDisplacement(
        const mfem::Vector& u) const noexcept;
    /*!
     * \brief get the local row defining the coarse coupling of the constraint
     * \return the normalized row of the reference node of the process. The row
     * is empty if the process has no constrained node.
     * \note in parallel computations, the constraint matrix is
     * processor-local: its difference rows tie the local nodes to a local
     * reference node. This row defines the normal displacement at the local
     * reference node, which must take the same value on all the MPI
     * processes. See `AbstractConstraint::getCoarseRow`.
     */
    [[nodiscard]] OptionalReference<const mfem::SparseMatrix> getCoarseRow()
        const noexcept override;
    //! \brief destructor
    ~UniformNormalDisplacementConstraint() override;

   private:
    //! \brief identifiers of the constrained boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief block structure of the constraint matrix
    mfem::Array<int> row_starts;
    //! \brief the constraint matrix `C` such that `C u = d`
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief right-hand side of the constraints, identically zero
    mfem::Vector constraint_rhs;
#ifdef MFEM_USE_MPI
    //! \brief communicator, parallel computations only
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */
    //! \brief normalized row of the reference node, used to recover the common
    //! normal displacement
    mfem::SparseMatrix reference_row;
  };  // end of struct UniformNormalDisplacementConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_UNIFORMNORMALDISPLACEMENTCONSTRAINT_HXX */