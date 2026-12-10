/*!
 * \file   include/MFEMMGIS/Constraints/ConstraintBase.hxx
 * \brief  This file declares the `ConstraintBase` class
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class for multi-point constraints
   *
   * This class provides the default implementations of the optional features
   * declared by `AbstractConstraint`: the constraint values are fixed, i.e.
   * `updateConstraintValue` does nothing, and the constraint has no coarse
   * coupling, i.e. `getCoarseRow` returns `nullptr`. Constraints whose value
   * depends on the time shall override `updateConstraintValue`.
   *
   * The constraint matrix, its row starts and its right-hand side remain pure
   * virtual: a concrete constraint shall provide them.
   *
   * \see AbstractConstraint
   */
  struct MFEM_MGIS_EXPORT ConstraintBase : AbstractConstraint {
    /*!
     * \brief update the value of the constraints
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the end of the time step
     * \return true on success
     * \note the default implementation does nothing, which means that the
     * constraint values are fixed. Constraints whose value depends on the
     * time shall override this method.
     */
    [[nodiscard]] bool updateConstraintValue(Context& ctx,
                                             const real t) noexcept override {
      return true;
    }
    /*!
     * \brief get the local row defining the coarse coupling of the constraint
     * \return `nullptr`, the constraint having no coarse coupling
     */
    [[nodiscard]] const mfem::SparseMatrix* getCoarseRow()
        const noexcept override {
      return nullptr;
    }
    //! \brief destructor
    ~ConstraintBase() override;
  };  // end of struct ConstraintBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTBASE_HXX */
