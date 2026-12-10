/*!
 * \file   include/MFEMMGIS/NormalSlidingConstraint.hxx
 * \brief  This file declares the `NormalSlidingConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_NORMALSLIDINGCONSTRAINT_HXX
#define LIB_MFEM_MGIS_NORMALSLIDINGCONSTRAINT_HXX

#include <memory>
#include <vector>
#include <functional>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractConstraint.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;

  /*!
   * \brief a multi-point constraint constraining the normal displacement on
   * a set of boundaries, while leaving the tangential displacement free
   *
   * This constraint is the multi-point counterpart of the sliding boundary
   * conditions demonstrated by MFEM Example 28: for each boundary node of
   * the selected boundary attributes, one row of the constraint matrix is
   * added for each selected attribute. The entries of the row are the
   * components of the outward unit normal to the boundary, scaled by the
   * local size of the boundary element, so that the constrained quantity
   * reads `h n . u = d`, where `h` is the local boundary element size and
   * `n` the outward unit normal in the reference configuration.
   *
   * \warning the normals are those of the reference configuration and are
   * hence independent of the current estimate of the solution
   */
  struct MFEM_MGIS_EXPORT NormalSlidingConstraint : public AbstractConstraint {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the normal displacement is constrained
     * \warning an exception is thrown if `boundary_attributes` is empty or
     * if one of the identifiers does not correspond to any boundary element
     * of the mesh
     */
    NormalSlidingConstraint(const FiniteElementDiscretization& fed,
                            std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor imposing an evolving normal displacement
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the normal displacement is constrained
     * \param[in] normal_displacement: function returning the imposed normal
     * displacement at the end of the time step. The constrained quantity
     * reads `h n . u = h g(t)`, where `h` is the local boundary element
     * size and `n` the outward unit normal, so that the imposed normal
     * displacement is `g(t)`.
     * \warning an exception is thrown if `boundary_attributes` is empty or
     * if one of the identifiers does not correspond to any boundary element
     * of the mesh
     */
    NormalSlidingConstraint(
        const FiniteElementDiscretization& fed,
        std::vector<size_type> boundary_attributes,
        std::function<real(const real)> normal_displacement);
    //! \brief deleted copy constructor
    NormalSlidingConstraint(const NormalSlidingConstraint&) = delete;
    //! \brief deleted copy assignment operator
    NormalSlidingConstraint& operator=(const NormalSlidingConstraint&) = delete;
    //! \brief move constructor
    NormalSlidingConstraint(NormalSlidingConstraint&&) = default;
    //! \brief move assignment operator
    NormalSlidingConstraint& operator=(NormalSlidingConstraint&&) = default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    bool updateConstraintRHS(Context& ctx, const real t) noexcept override;
    //! \brief destructor
    ~NormalSlidingConstraint() override;

   private:
    //! \brief identifiers of the constrained boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief block structure of the constraint matrix
    mfem::Array<int> row_starts;
    //! \brief the constraint matrix `C` such that `C u = d`
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief right-hand side of the constraints
    mfem::Vector constraint_rhs;
    //! \brief scale factor of each constraint row, i.e. the norm of each row
    //! of the constraint matrix
    std::vector<real> row_scales;
    //! \brief imposed normal displacement, if any
    std::function<real(const real)> normal_displacement;
  };  // end of struct NormalSlidingConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NORMALSLIDINGCONSTRAINT_HXX */
