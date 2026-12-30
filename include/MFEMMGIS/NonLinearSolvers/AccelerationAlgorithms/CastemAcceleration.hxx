/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CastemAcceleration.hxx
 * \brief  This file declares the `CastemAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CASTEMACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CASTEMACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief Castem acceleration of a fixed-point iteration.
 *
 * The extrapolation scheme of the Cast3M solver: every `AccelerationPeriod`
 * updates, the next iterate is a linear combination of the three last
 * iterates, the coefficients being such that the combination of the three
 * last residuals is projected onto the null space of the two last residual
 * differences (a Gram-Schmidt orthogonalization of the residual differences).
 * When the two residual differences are nearly collinear, the combination
 * degenerates to the two last iterates.
 *
 * The acceleration is run from the `AccelerationTrigger` update (4 by
 * default, minimum 3) and every `AccelerationPeriod` updates (2 by default,
 * minimum 1). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm
 */
struct CastemAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger`,
   * `AccelerationPeriod` and `AccelerationEpsilon` keys set the trigger, the
   * period and the degeneracy scale, the defaults being used when they are
   * absent. The caller is responsible for validating them
   */
  explicit CastemAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  CastemAcceleration(const CastemAcceleration&) = delete;
  //! \brief do not move
  CastemAcceleration(CastemAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const CastemAcceleration&) -> CastemAcceleration& = delete;
  //! \brief do not move
  auto operator=(CastemAcceleration&&) -> CastemAcceleration& = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~CastemAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief iterate three updates ago
  mfem::Vector ca_u0;
  //! \brief previous iterate
  mfem::Vector ca_u1;
  //! \brief current iterate
  mfem::Vector ca_u2;
  //! \brief residual three updates ago
  mfem::Vector ca_r0;
  //! \brief previous residual
  mfem::Vector ca_r1;
  //! \brief current residual
  mfem::Vector ca_r2;
  //! \brief first orthogonalized residual difference
  mfem::Vector ca_n0;
  //! \brief second orthogonalized residual difference
  mfem::Vector ca_n1;
  //! \brief scratch vector
  mfem::Vector ca_tmp0;
  //! \brief scratch vector
  mfem::Vector ca_tmp1;
  //! \brief update from which the acceleration is active
  int ca_trigger = 4;
  //! \brief period of the acceleration
  int ca_period = 2;
  //! \brief scale of the underlying iteration tolerance in the guards
  real ca_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CASTEMACCELERATION_HXX */