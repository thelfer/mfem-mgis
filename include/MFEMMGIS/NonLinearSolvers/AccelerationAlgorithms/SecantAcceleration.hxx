/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SecantAcceleration.hxx
 * \brief  This file declares the `SecantAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_SECANTACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_SECANTACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief vector secant acceleration of a fixed-point iteration.
 *
 * The acceleration factor is the least-squares ratio relating the update of
 * the fixed-point residuals to the update of the iterates: letting du and dr
 * the differences of the two last iterates and residuals, the factor is
 * (r.dr)/(dr.dr) and the accelerated iterate is the current iterate minus
 * this factor times du. It is the vector generalization of the scalar secant
 * relation and damps the iteration when the residual update is aligned with
 * the iterate update.
 *
 * The acceleration is run from the `AccelerationTrigger` update (3 by default,
 * minimum 3). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm
 */
struct SecantAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit SecantAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  SecantAcceleration(const SecantAcceleration&) = delete;
  //! \brief do not move
  SecantAcceleration(SecantAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const SecantAcceleration&) -> SecantAcceleration& = delete;
  //! \brief do not move
  auto operator=(SecantAcceleration&&) -> SecantAcceleration& = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~SecantAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate
  mfem::Vector sa_u0;
  //! \brief current iterate
  mfem::Vector sa_u1;
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector sa_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector sa_r1;
  //! \brief update from which the acceleration is active
  int sa_trigger = 3;
  //! \brief scale of the underlying iteration tolerance in the guards
  real sa_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_SECANTACCELERATION_HXX */