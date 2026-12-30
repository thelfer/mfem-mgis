/*!
 * \file   include/MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx
 * \brief  This file declares the `ImposedNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_IMPOSEDNORMALDISPLACEMENTCONSTRAINT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_IMPOSEDNORMALDISPLACEMENTCONSTRAINT_HXX

#include <memory>
#include <vector>
#include <functional>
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
   * \brief a multi-point constraint constraining the normal displacement on
   * a set of boundaries, while leaving the tangential displacement free
   *
   * This constraint is the multi-point counterpart of the sliding boundary
   * conditions demonstrated by MFEM Example 28: for each boundary node of
   * the selected boundary attributes, one row of the constraint matrix is
   * added for each selected attribute. The entries of the row are the
   * components of the normal to the boundary element associated with the
   * node, scaled by a local factor, so that the constrained quantity reads
   * `h n . u = d`, where `n` is the unit normal and `h` a local scale
   * factor. The normal is computed from the Jacobian of the boundary
   * element by `mfem::CalcOrtho`: in 2D it is the tangent of the boundary
   * element rotated clockwise by 90 degrees, and in 3D it is the cross
   * product of the two parametric tangent vectors of the surface element.
   *
   * \warning the direction of the normal depends on the ordering of the
   * nodes of the boundary elements, i.e. on their orientation, and is not
   * necessarily outward. The normals are those of the reference
   * configuration and are hence independent of the current estimate of
   * the solution. When a node is shared by several boundary elements of
   * the same attribute, the normals are averaged.
   * \note the vector dimension of the finite element space must be equal to
   * the spatial dimension of the mesh, as required by
   * buildNormalConstraints, which computes the normals with
   * mfem::CalcOrtho; an exception is thrown otherwise
   * \see buildNormalConstraints
   */
  struct MFEM_MGIS_EXPORT ImposedNormalDisplacementConstraint
      : public ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the normal displacement is constrained
     * \warning an exception is thrown if `boundary_attributes` is empty or
     * if one of the identifiers does not correspond to any boundary element
     * of the mesh
     */
    ImposedNormalDisplacementConstraint(
        const FiniteElementDiscretization& fed,
        std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor imposing an evolving normal displacement
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries on which
     * the normal displacement is constrained
     * \param[in] normal_displacement: function returning the imposed normal
     * displacement at the end of the time step. The constrained quantity
     * reads `h n . u = h g(t)`, where `n` is the unit normal and `h` a
     * local scale factor, so that the imposed normal displacement is
     * `g(t)`. The sign of `g(t)` depends on the orientation of the
     * boundary elements, see the class documentation.
     * \warning an exception is thrown if `boundary_attributes` is empty or
     * if one of the identifiers does not correspond to any boundary element
     * of the mesh. A non-zero imposed normal displacement requires the
     * normal to be oriented outward, which presupposes that the
     * constrained boundary is a true boundary, i.e. that each constrained
     * boundary element belongs to a unique volume element. An exception is
     * also thrown if this is not the case.
     */
    ImposedNormalDisplacementConstraint(
        const FiniteElementDiscretization& fed,
        std::vector<size_type> boundary_attributes,
        std::function<real(const real)> normal_displacement);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries
     * on which the normal displacement is constrained. Integers are
     * interpreted as boundary identifiers and strings as regular
     * expressions selecting boundaries by names. Both parameters are
     * mutually exclusive;
     * - `NormalDisplacement`: function returning the imposed normal
     * displacement at the end of the time step, see the constructor imposing
     * an evolving normal displacement. The normal displacement is zero if
     * this parameter is absent.
     * - `Strategy`: enforcement strategy, `Elimination` (the default) or
     * `LagrangeMultipliers`, see `AbstractConstraint::getStrategy`.
     * \warning an exception is thrown if no boundary is selected or if one
     * of the selected boundaries does not correspond to any boundary element
     * of the mesh. The warnings associated with the constructor imposing an
     * evolving normal displacement also apply when `NormalDisplacement` is
     * present.
     * \see ConstraintFactory
     */
    ImposedNormalDisplacementConstraint(const FiniteElementDiscretization& fed,
                                        const Parameters& params);
    //! \brief deleted copy constructor
    ImposedNormalDisplacementConstraint(
        const ImposedNormalDisplacementConstraint&) = delete;
    //! \brief deleted copy assignment operator
    ImposedNormalDisplacementConstraint& operator=(
        const ImposedNormalDisplacementConstraint&) = delete;
    //! \brief move constructor
    ImposedNormalDisplacementConstraint(ImposedNormalDisplacementConstraint&&) =
        default;
    //! \brief move assignment operator
    ImposedNormalDisplacementConstraint& operator=(
        ImposedNormalDisplacementConstraint&&) = default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    bool updateConstraintValue(Context& ctx, const real t) noexcept override;
    //! \brief destructor
    ~ImposedNormalDisplacementConstraint() override;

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
  };  // end of struct ImposedNormalDisplacementConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_IMPOSEDNORMALDISPLACEMENTCONSTRAINT_HXX */
