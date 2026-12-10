/*!
 * \file   include/MFEMMGIS/AbstractConstraint.hxx
 * \brief  This file declares the `AbstractConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_ABSTRACTCONSTRAINT_HXX
#define LIB_MFEM_MGIS_ABSTRACTCONSTRAINT_HXX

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
   * \see ImposedNormalDisplacementConstraint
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
     * \brief update the right-hand side of the constraints
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success
     * \note this method is called at the beginning of each time step, with
     * the time at the end of the time step, before the non linear solver is
     * called. The default implementation does nothing, which means that the
     * right-hand side is fixed. Constraints whose right-hand side depends
     * on the time shall override this method.
     */
    [[nodiscard]] virtual bool updateConstraintRHS(Context&,
                                                   const real) noexcept {
      return true;
    }
    //! \brief destructor
    virtual ~AbstractConstraint() noexcept;
  };  // end of struct AbstractConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_ABSTRACTCONSTRAINT_HXX */
