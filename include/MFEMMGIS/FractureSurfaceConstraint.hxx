/*!
 * \file   include/MFEMMGIS/FractureSurfaceConstraint.hxx
 * \brief  This file declares the `FractureSurfaceConstraint` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#ifndef LIB_MFEM_MGIS_FRACTURESURFACECONSTRAINT_HXX
#define LIB_MFEM_MGIS_FRACTURESURFACECONSTRAINT_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ConstraintBase.hxx"

namespace mfem_mgis {

  // forward declarations
  struct FiniteElementDiscretization;
  struct Parameters;
  struct ConstraintFactory;

  /*!
   * \brief a unilateral multi-point constraint forbidding the interpenetration
   * of a fracture surface
   *
   * This constraint is the unilateral counterpart of
   * `ImposedNormalDisplacementConstraint`: whereas the latter prescribes the
   * normal displacement (`n . u = g`), this constraint imposes the inequality
   *
   * ```
   * n_i . u_i <= 0
   * ```
   *
   * for each constrained node `i`, where `n_i` is the outward normal.
   * Physically, it models a fracture surface that cannot interpenetrate: with
   * the normals oriented into the crack, a face moving along its normal (`n . u
   * > 0`) would interpenetrate the opposite face and is forbidden, while motion
   * against the normal (`n . u < 0`) opens the crack and is free.
   *
   * The constraint is handled by an active-set method implemented in
   * `ConstrainedNewtonSolver`: the candidate rows (one per constrained node,
   * built as in `ImposedNormalDisplacementConstraint`) are stored internally,
   * and the rows of the active set `A = {i : n_i . u_i >= -tol}` are exposed to
   * the solver as equalities `n_i . u_i = 0`. The active set is updated from
   * the current solution estimate after each non linear solve, until it
   * stabilises. The Lagrange multipliers returned by
   * `NonLinearEvolutionProblemImplementationBase::getConstraintMultipliers`
   * are the contact pressures on the active rows.
   *
   * \warning the direction of the normal depends on the ordering of the nodes
   * of the boundary elements, i.e. on their orientation, and the inequality
   * `n . u <= 0` presumes that the normals are oriented outward; the
   * constrained boundary shall therefore be a true boundary whose normals point
   * outward. \note the vector dimension of the finite element space must be
   * equal to the spatial dimension of the mesh, as required by
   * mfem::BuildNormalConstraints, which computes the normals with
   * mfem::CalcOrtho; an exception is thrown otherwise \see
   * ImposedNormalDisplacementConstraint
   */
  struct MFEM_MGIS_EXPORT FractureSurfaceConstraint : public ConstraintBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] boundary_attributes: identifiers of the boundaries forming
     * the fracture surface
     * \warning an exception is thrown if `boundary_attributes` is empty or if
     * one of the identifiers does not correspond to any boundary element of
     * the mesh
     */
    FractureSurfaceConstraint(const FiniteElementDiscretization& fed,
                              std::vector<size_type> boundary_attributes);
    /*!
     * \brief constructor taking the parameters of the constraint
     * \param[in] fed: finite element discretization
     * \param[in] params: parameters of the constraint. The following
     * parameters are accepted:
     * - `Boundary` or `Boundaries`: identifiers or names of the boundaries
     * forming the fracture surface. Integers are interpreted as boundary
     * identifiers and strings as regular expressions selecting boundaries by
     * names. Both parameters are mutually exclusive.
     * \warning an exception is thrown if no boundary is selected or if one of
     * the selected boundaries does not correspond to any boundary element of
     * the mesh
     * \see ConstraintFactory
     */
    FractureSurfaceConstraint(const FiniteElementDiscretization& fed,
                              const Parameters& params);
    //! \brief deleted copy constructor
    FractureSurfaceConstraint(const FractureSurfaceConstraint&) = delete;
    //! \brief deleted copy assignment operator
    FractureSurfaceConstraint& operator=(const FractureSurfaceConstraint&) =
        delete;
    //! \brief move constructor
    FractureSurfaceConstraint(FractureSurfaceConstraint&&) = default;
    //! \brief move assignment operator
    FractureSurfaceConstraint& operator=(FractureSurfaceConstraint&&) = default;
    const mfem::SparseMatrix& getConstraintMatrix() const noexcept override;
    const mfem::Array<int>& getRowStarts() const noexcept override;
    const mfem::Vector& getConstraintRHS() const noexcept override;
    bool isUnilateral() const noexcept override;
    const mfem::SparseMatrix* getCandidateConstraintMatrix()
        const noexcept override;
    bool updateActiveSet(Context& ctx, const mfem::Vector& u) noexcept override;
    //! \brief destructor
    ~FractureSurfaceConstraint() override;

   private:
    /*!
     * \brief rebuild the exposed constraint data (matrix, row starts and
     * right-hand side) from the active set
     */
    void rebuildExposedData() noexcept;
    //! \brief identifiers of the constrained boundaries
    std::vector<size_type> boundary_attributes;
    //! \brief block structure of the candidate matrix
    mfem::Array<int> candidate_row_starts;
    //! \brief the full candidate constraint matrix, holding one row per
    //! constrained node (the same rows as
    //! `ImposedNormalDisplacementConstraint`)
    std::unique_ptr<mfem::SparseMatrix> candidate_matrix;
    //! \brief scale factor of each candidate row, i.e. the norm of each row of
    //! the candidate matrix
    std::vector<real> row_scales;
    //! \brief the active set, one boolean per candidate row
    std::vector<char> active_rows;
    //! \brief the exposed constraint matrix, holding the rows of the active set
    std::unique_ptr<mfem::SparseMatrix> constraint_matrix;
    //! \brief block structure of the exposed constraint matrix
    mfem::Array<int> row_starts;
    //! \brief right-hand side of the exposed constraints (zero)
    mfem::Vector constraint_rhs;
    //! \brief work vector used to compute the gaps `n_i . u_i`
    mutable mfem::Vector gap_work;
  };  // end of struct FractureSurfaceConstraint

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_FRACTURESURFACECONSTRAINT_HXX */