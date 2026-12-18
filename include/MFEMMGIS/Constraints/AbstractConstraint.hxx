/*!
 * \file   include/MFEMMGIS/Constraints/AbstractConstraint.hxx
 * \brief  This file declares the `AbstractConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX

#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Context;

  /*!
   * \brief abstract base class for multi-point constraints
   *
   * A multi-point constraint reads `C u = d`, where `C` is a sparse matrix
   * whose columns are numbered in the true degrees of freedom of the finite
   * element space of the problem to which the constraint is added and `d` is
   * a known right-hand side.
   *
   * The rows of `C` can be grouped into blocks described by `row_starts`:
   * the rows whose indices belong to the interval
   * `[row_starts[k],row_starts[k+1])` define a block that can be treated
   * independently of the other blocks. Such a block structure is required by
   * elimination-based solvers, see `ConstrainedNewtonSolver`.
   *
   * This class is a pure interface: it defines the contract a constraint
   * shall fulfil, without providing any implementation. Default
   * implementations of the optional features are provided by `ConstraintBase`.
   *
   * \see ConstraintBase, ImposedNormalDisplacementConstraint
   */
  struct MFEM_MGIS_EXPORT AbstractConstraint {
    /*!
     * \brief get the constraint matrix
     * \return the constraint matrix `C` such that `C u = d`, where `u` are
     * the true degrees of freedom of the finite element space of the problem
     * to which the constraint is added
     */
    [[nodiscard]] virtual const mfem::SparseMatrix& getConstraintMatrix()
        const noexcept = 0;
    /*!
     * \brief get the row starts of the constraint matrix
     * \return an array of indices `row_starts` such that the rows whose
     * indices belong to the interval `[row_starts[k],row_starts[k+1])`
     * define a block of rows that can be treated independently of the other
     * blocks. The size of the array is thus `nblocks+1`, where `nblocks` is
     * the number of blocks. The first entry is zero and the last entry is
     * the number of rows of the constraint matrix.
     */
    [[nodiscard]] virtual const mfem::Array<int>& getRowStarts()
        const noexcept = 0;
    /*!
     * \brief get the right-hand side of the constraints
     * \return the vector `d` such that `C u = d`
     * \note the size of `d` is the number of rows of the constraint matrix
     */
    [[nodiscard]] virtual const mfem::Vector& getConstraintRHS()
        const noexcept = 0;
    /*!
     * \brief update the value of the constraints
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success
     * \note this method is called at the beginning of each time step, with
     * the time at the end of the time step, before the non linear solver is
     * called. The default implementation provided by `ConstraintBase` does
     * nothing, which means that the constraint values are fixed. Constraints
     * whose value depends on the time shall override this method.
     */
    [[nodiscard]] virtual bool updateConstraintValue(Context& ctx,
                                                     const real t) noexcept = 0;
    /*!
     * \brief get the local row defining the coarse coupling of the constraint
     * \return the local row `b` defining the scalar quantity `b u` that must
     * take the same value on all the MPI processes, or `nullptr` if the
     * constraint has no coarse coupling. The row is empty if the process has no
     * constrained degree of freedom.
     * \note some constraints tie degrees of freedom that span several MPI
     * processes, so that their block structure is not processor-local. The
     * elimination-based solvers use this row to tie together the values taken
     * by the quantity `b u` on the different processes. See
     * `UniformNormalDisplacementConstraint`. The default implementation
     * provided by `ConstraintBase` returns `nullptr`.
     */
    [[nodiscard]] virtual const mfem::SparseMatrix* getCoarseRow()
        const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractConstraint() noexcept;
  };  // end of struct AbstractConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_ABSTRACTCONSTRAINT_HXX */
