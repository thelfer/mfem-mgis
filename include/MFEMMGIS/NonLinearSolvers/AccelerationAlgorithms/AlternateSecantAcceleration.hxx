/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AlternateSecantAcceleration.hxx
 * \brief  This file declares the `AlternateSecantAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATESECANTACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATESECANTACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief alternate secant acceleration of a fixed-point iteration.
 *
 * Same least-squares secant factor as the secant acceleration, applied to the
 * update of the iterates: letting du and dr the differences of the two last
 * iterates and residuals, the factor is (dr.r)/(dr.dr) and the accelerated
 * iterate is the current iterate minus this factor times du. The variant of
 * the secant acceleration of the Cast3M solver family.
 *
 * The acceleration is run from the `AccelerationTrigger` update (2 by default,
 * minimum 2). The degeneracy scale is set by the optional
 * `AccelerationEpsilon` parameter (1 by default). The iteration history is
 * left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm and SecantAcceleration
 */
struct AlternateSecantAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit AlternateSecantAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  AlternateSecantAcceleration(const AlternateSecantAcceleration&) = delete;
  //! \brief do not move
  AlternateSecantAcceleration(AlternateSecantAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const AlternateSecantAcceleration&)
      -> AlternateSecantAcceleration& = delete;
  //! \brief do not move
  auto operator=(AlternateSecantAcceleration&&) -> AlternateSecantAcceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~AlternateSecantAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate
  mfem::Vector as_u0;
  //! \brief current iterate
  mfem::Vector as_u1;
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector as_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector as_r1;
  //! \brief update from which the acceleration is active
  int as_trigger = 2;
  //! \brief scale of the underlying iteration tolerance in the guards
  real as_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_ALTERNATESECANTACCELERATION_HXX */