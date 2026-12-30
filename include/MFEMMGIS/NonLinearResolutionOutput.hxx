/*!
 * \file   include/MFEMMGIS/NonLinearResolutionOutput.hxx
 * \brief  This file declares the `NonLinearResolutionOutput` class
 * \author Thomas Helfer
 * \date   09/12/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_NONLINEARRESOLUTIONOUTPUT_HXX
#define LIB_MFEMMGIS_NONLINEARRESOLUTIONOUTPUT_HXX

#include <limits>
#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/ComputeNextStateOutput.hxx"

namespace mfem_mgis {

  /*!
   * \brief structure storing information about a non linear resolution
   */
  struct NonLinearResolutionOutput {
    /*!
     * \brief status of the resolution:
     * - true if the non linear resolution converged
     * - false if the non linear resolution did not converge or could not be
     *   performed: see `convergenceFailure`
     */
    bool status = false;
    /*!
     * \brief tells if a resolution failure stems from a convergence issue
     *
     * When the status is false, this flag is true if the non linear
     * resolution did not converge and false if the resolution could not be
     * performed at all, e.g. because a required solver is not set. The
     * latter failures cannot be recovered by reducing the time increment.
     *
     * \note this flag is meaningless when the status is true
     */
    bool convergenceFailure = true;
    /*!
     * \brief initial norm of the residual
     * \note this may not be defined by every solver (in particular by the ones
     * based on PETSc)
     */
    real initial_residual_norm = std::numeric_limits<real>::quiet_NaN();
    //! \brief final norm of the residual
    real final_residual_norm = std::numeric_limits<real>::quiet_NaN();
    //! \brief number of iterations
    size_type iterations = size_type{};
    /*!
     * \brief number of active-set iterations carried out to stabilise the
     * active sets of the unilateral constraints
     * \note this is zero for the solvers which do not enforce unilateral
     * constraints, e.g. the PETSc-based ones
     */
    size_type active_set_iterations = size_type{};
    //! \brief information collected during the iterations
    std::vector<Parameter> iterations_information;
    /*!
     * \brief conversion operator to a boolean
     * \return the status of the resolution
     */
    inline operator bool() const { return this->status; }
  };  // end of struct NonLinearResolutionOutput

  /*!
   * \brief convert a non linear resolution output
   * \return a set of parameters containing the same information as the given
   * non linear resolution output if the status is valid or an empty optional
   * otherwise.
   *
   * \param[in] output: non linear resolution output
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::optional<ComputeNextStateOutput>
  convertToComputeNextStateOutput(
      const NonLinearResolutionOutput& output) noexcept;

  /*!
   * \brief check if the given non linear resolution output is invalid
   * \param[in] r: non linear resolution output
   * \return if the given non linear resolution output is invalid
   */
  [[nodiscard]] inline bool isInvalid(
      const NonLinearResolutionOutput& r) noexcept {
    return !r;
  }  // end of isInvalid

}  // end of namespace mfem_mgis

namespace mgis::internal {

  //! \brief specialisation for non linear resolution outputs
  template <>
  struct InvalidValueTraits<mfem_mgis::NonLinearResolutionOutput> {
    //! \brief tag indicating that this class is properly specialized
    static constexpr bool isSpecialized = true;
    //! \return an invalid non linear resolution output
    static mfem_mgis::NonLinearResolutionOutput getValue() noexcept {
      return {};
    }
  };

}  // end of namespace mgis::internal

#endif /* LIB_MFEMMGIS_NONLINEARRESOLUTIONOUTPUT_HXX */
