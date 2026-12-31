/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactCondensedModel.hxx
 * \brief  This file declares the condensation of the structure on the contact
 * nodes and the associated model of the interior point iterations
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTCONDENSEDMODEL_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTCONDENSEDMODEL_HXX

#include <vector>
#include <mfem/config/config.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactModel.hxx"

#if defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE)
#include <mfem/linalg/mumps.hpp>

namespace mfem_mgis {

  /*!
   * \brief condensation of the tangent of the structure on the degrees of
   * freedom of the contact nodes
   *
   * Between two iterations of the interior point method, only the blocks of the
   * contact nodes change. The other degrees of freedom are eliminated once for
   * all by `MUMPS`, which returns the Schur complement on the first process of
   * the communicator.
   *
   * The matrix which is factorized is the tangent of the structure whose
   * contact nodes are clamped. It is regular even if the structure is only held
   * by the contact.
   *
   * The dense part of the condensation runs on the first process of the
   * communicator and grows with the cube of the number of contact degrees of
   * freedom: it was not measured beyond about 3000 contact degrees of
   * freedom, or on more than 3 processes.
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactCondensation {
    /*!
     * \brief constructor. The condensation is performed if it is useful
     * \param[in] A: tangent of the structure
     * \param[in] contact_dofs: degrees of freedom of the contact nodes of this
     * process, in the numbering of the rows of `A` owned by this process
     */
    InteriorPointContactCondensation(const mfem::HypreParMatrix& A,
                                     const std::vector<int>& contact_dofs);
    InteriorPointContactCondensation(InteriorPointContactCondensation&&) =
        delete;
    InteriorPointContactCondensation(const InteriorPointContactCondensation&) =
        delete;
    InteriorPointContactCondensation& operator=(
        InteriorPointContactCondensation&&) = delete;
    InteriorPointContactCondensation& operator=(
        const InteriorPointContactCondensation&) = delete;
    /*!
     * \return true if the condensation has been performed and if no operation
     * failed. The result is the same on all the processes. The condensation is
     * not performed if there is no contact node, if there is no other degree of
     * freedom or if the factorizations of the Schur complement would cost more
     * than the ones of the coupled system, e.g. if the structure is a thin
     * sheet whose nodes are almost all close to the rigid body.
     */
    [[nodiscard]] bool isValid() const noexcept;
    /*!
     * \return the Schur complement. It is empty except on the first process
     */
    [[nodiscard]] const mfem::DenseMatrix& getSchurComplement() const noexcept;
    /*!
     * \brief condense a right hand side
     * \param[in] b: right hand side, on the rows owned by this process
     * \return the condensed right hand side. It is empty except on the first
     * process
     */
    [[nodiscard]] mfem::Vector condense(const mfem::Vector& b);
    /*!
     * \brief compute the solution on all the degrees of freedom, for the last
     * right hand side which has been condensed
     * \param[in] u: solution on the degrees of freedom of the contact nodes,
     * only used on the first process
     * \return the solution on the rows owned by this process
     */
    [[nodiscard]] mfem::Vector expand(const mfem::Vector& u);
    //! \brief destructor
    ~InteriorPointContactCondensation();

   private:
    /*!
     * \brief call `MUMPS`
     * \param[in] job: identifier of the operation
     */
    void run(const int job);
    //! \brief communicator
    MPI_Comm comm;
    //! \brief data of `MUMPS`
    DMUMPS_STRUC_C data = {};
    //! \brief degrees of freedom of the contact nodes of all the processes,
    //! numbered from one, on the first process
    std::vector<MUMPS_INT> dofs;
    //! \brief number of rows owned by this process
    int number_of_local_rows;
    //! \brief boolean stating if the condensation is usable
    bool valid = false;
    //! \brief Schur complement
    mfem::DenseMatrix schur_complement;
    //! \brief values on all the rows, on the first process
    std::vector<double> values;
    //! \brief values on the degrees of freedom of the contact nodes
    std::vector<double> contact_values;
  };  // end of struct InteriorPointContactCondensation

  /*!
   * \brief model of the interior point iterations after the condensation of the
   * structure on the contact nodes
   *
   * The unknowns of the contact nodes other than the displacements are
   * eliminated node by node: a linear step only requires the factorization of a
   * dense matrix whose size is the number of degrees of freedom of the contact
   * nodes. A step of iterative refinement on the four equations of the coupled
   * system compensates the loss of precision of this elimination when the
   * reactions or the kinematic vectors vanish.
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactCondensedModel final
      : public InteriorPointContactExtendedModel {
    /*!
     * \brief constructor
     * \param[in] complement: Schur complement of the tangent of the structure
     * \param[in] contact_rows: contact rows
     * \param[in] residual: condensed residual, without the contact forces
     * \param[in] kinematic_term: gaps and slips
     * \param[in] number_of_nodes: number of contact nodes
     * \param[in] cone_dimension: dimension of the cones
     * \note the arguments are stored by reference
     */
    InteriorPointContactCondensedModel(const mfem::DenseMatrix& complement,
                                       const mfem::SparseMatrix& contact_rows,
                                       const mfem::Vector& residual,
                                       const mfem::Vector& kinematic_term,
                                       const int number_of_nodes,
                                       const int cone_dimension);
    [[nodiscard]] bool linearStep(const mfem::Vector& state,
                                  const mfem::Vector& rhs,
                                  mfem::Vector& delta) const override;
    //! \brief destructor
    ~InteriorPointContactCondensedModel() override = default;

   private:
    /*!
     * \brief factorize the condensed matrix
     * \param[in] state: state of the iteration
     * \return false if the matrix is singular
     */
    [[nodiscard]] bool factorize(const mfem::Vector& state) const;
    /*!
     * \brief solve the linearized equations by the elimination of the reactions
     * and of the kinematic vectors
     * \param[in] state: state of the iteration
     * \param[in] rhs: right hand side
     * \param[out] delta: solution
     */
    void eliminateAndSolve(const mfem::Vector& state,
                           const mfem::Vector& rhs,
                           mfem::Vector& delta) const;
    /*!
     * \brief subtract the product of the jacobian matrix and of a vector
     * \param[in] state: state of the iteration
     * \param[in] delta: vector
     * \param[in, out] r: vector from which the product is subtracted
     */
    void subtractJacobianProduct(const mfem::Vector& state,
                                 const mfem::Vector& delta,
                                 mfem::Vector& r) const;
    //! \brief Schur complement of the tangent of the structure
    const mfem::DenseMatrix& S;
    //! \brief factors of the condensed matrix
    mutable mfem::DenseMatrix factors;
    //! \brief pivots of the condensed matrix
    mutable std::vector<int> pivots;
  };  // end of struct InteriorPointContactCondensedModel

}  // end of namespace mfem_mgis

#endif /* defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE) */

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTCONDENSEDMODEL_HXX */
