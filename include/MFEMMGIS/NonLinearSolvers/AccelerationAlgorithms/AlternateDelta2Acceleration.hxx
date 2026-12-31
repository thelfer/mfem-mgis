/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateDelta2Acceleration.hxx
 * \brief  This file declares the `AlternateDelta2Acceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATEDELTA2ACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATEDELTA2ACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief second-difference alternate acceleration of a fixed-point iteration.
 *
 * At the trigger update the acceleration is the alternate secant step. From
 * the next update, the accelerated iterate is the current iterate minus a
 * factor times the second difference of the iterates: the factor is the
 * least-squares ratio (d2r.r)/(d2r.d2r) projecting the current residual on
 * the second difference of the residuals, which cancels the leading quadratic
 * error mode of the iteration.
 *
 * The acceleration is run from the `AccelerationTrigger` update (3 by default,
 * minimum 3). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm and AlternateSecantAcceleration
 */
struct AlternateDelta2Acceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit AlternateDelta2Acceleration(const Parameters& model_parameters);
  //! \brief do not copy
  AlternateDelta2Acceleration(const AlternateDelta2Acceleration&) = delete;
  //! \brief do not move
  AlternateDelta2Acceleration(AlternateDelta2Acceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const AlternateDelta2Acceleration&)
      -> AlternateDelta2Acceleration& = delete;
  //! \brief do not move
  auto operator=(AlternateDelta2Acceleration&&) -> AlternateDelta2Acceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~AlternateDelta2Acceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate
  mfem::Vector ad_u0;
  //! \brief current iterate
  mfem::Vector ad_u1;
  //! \brief difference of the two last iterates, one update ago
  mfem::Vector ad_du0;
  //! \brief difference of the two last iterates
  mfem::Vector ad_du1;
  //! \brief second difference of the iterates
  mfem::Vector ad_d2u;
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector ad_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector ad_r1;
  //! \brief difference of the two last residuals, one update ago
  mfem::Vector ad_dr0;
  //! \brief difference of the two last residuals
  mfem::Vector ad_dr1;
  //! \brief second difference of the residuals
  mfem::Vector ad_d2r;
  //! \brief update from which the acceleration is active
  int ad_trigger = 3;
  //! \brief scale of the underlying iteration tolerance in the guards
  real ad_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATEDELTA2ACCELERATION_HXX */