/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossedDelta2Acceleration.hxx
 * \brief  This file declares the `CrossedDelta2Acceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSEDDELTA2ACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSEDDELTA2ACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief crossed second-difference acceleration of a fixed-point iteration.
 *
 * At the trigger update the acceleration is the crossed secant step: the
 * least-squares factor (du.dr)/(dr.dr) relating the iterate update to the
 * residual difference is applied to the current residual. From the next
 * update, the same crossed factor is built on the second difference of the
 * residuals and applied to the first residual difference: the accelerated
 * iterate is the current iterate minus the factor times the residual
 * difference.
 *
 * The acceleration is run from the `AccelerationTrigger` update (3 by default,
 * minimum 3). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm and CrossSecantAcceleration
 */
struct CrossedDelta2Acceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit CrossedDelta2Acceleration(const Parameters& model_parameters);
  //! \brief do not copy
  CrossedDelta2Acceleration(const CrossedDelta2Acceleration&) = delete;
  //! \brief do not move
  CrossedDelta2Acceleration(CrossedDelta2Acceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const CrossedDelta2Acceleration&)
      -> CrossedDelta2Acceleration& = delete;
  //! \brief do not move
  auto operator=(CrossedDelta2Acceleration&&) -> CrossedDelta2Acceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~CrossedDelta2Acceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate
  mfem::Vector cd_u0;
  //! \brief current iterate
  mfem::Vector cd_u1;
  //! \brief difference of the two last iterates
  mfem::Vector cd_du;
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector cd_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector cd_r1;
  //! \brief difference of the two last residuals, one update ago
  mfem::Vector cd_dr0;
  //! \brief difference of the two last residuals
  mfem::Vector cd_dr1;
  //! \brief second difference of the residuals
  mfem::Vector cd_d2r;
  //! \brief update from which the acceleration is active
  int cd_trigger = 3;
  //! \brief scale of the underlying iteration tolerance in the guards
  real cd_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSEDDELTA2ACCELERATION_HXX */