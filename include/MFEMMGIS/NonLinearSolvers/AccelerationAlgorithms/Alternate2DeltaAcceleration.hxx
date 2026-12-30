/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/Alternate2DeltaAcceleration.hxx
 * \brief  This file declares the `Alternate2DeltaAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATE2DELTACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATE2DELTACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief two-difference alternate secant acceleration of a fixed-point
 * iteration.
 *
 * At the trigger update the acceleration is the alternate secant step: the
 * least-squares factor (dr.r)/(dr.dr) relating the two last residual
 * differences to the iterate update. From the next update, the accelerated
 * iterate is a linear combination of the two last iterate updates, the
 * coefficients being such that the combination of the two last residual
 * differences matches the current residual (a two-dimensional least-squares
 * fit). The fit is skipped when the two residual differences are nearly
 * collinear, the alternate secant step being run instead.
 *
 * The acceleration is run from the `AccelerationTrigger` update (2 by default,
 * minimum 2). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm and AlternateSecantAcceleration
 */
struct Alternate2DeltaAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit Alternate2DeltaAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  Alternate2DeltaAcceleration(const Alternate2DeltaAcceleration&) = delete;
  //! \brief do not move
  Alternate2DeltaAcceleration(Alternate2DeltaAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const Alternate2DeltaAcceleration&)
      -> Alternate2DeltaAcceleration& = delete;
  //! \brief do not move
  auto operator=(Alternate2DeltaAcceleration&&) -> Alternate2DeltaAcceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~Alternate2DeltaAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate
  mfem::Vector a2_u0;
  //! \brief current iterate
  mfem::Vector a2_u1;
  //! \brief difference of the two last iterates, one update ago
  mfem::Vector a2_du0;
  //! \brief difference of the two last iterates
  mfem::Vector a2_du1;
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector a2_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector a2_r1;
  //! \brief difference of the two last residuals, one update ago
  mfem::Vector a2_dr0;
  //! \brief difference of the two last residuals
  mfem::Vector a2_dr1;
  //! \brief update from which the acceleration is active
  int a2_trigger = 2;
  //! \brief scale of the underlying iteration tolerance in the guards
  real a2_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATE2DELTACCELERATION_HXX */