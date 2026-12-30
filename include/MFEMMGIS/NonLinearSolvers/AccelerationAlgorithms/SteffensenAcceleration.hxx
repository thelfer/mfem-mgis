/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/SteffensenAcceleration.hxx
 * \brief  This file declares the `SteffensenAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_STEFFENSENACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_STEFFENSENACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief Steffensen acceleration of a fixed-point iteration.
 *
 * Steffensen's method is the componentwise Aitken extrapolation applied to
 * the fixed-point iteration: every two iterations, each component of the
 * iterate is replaced by the Aitken estimate built from the two last
 * differences of that component, which removes the leading geometric error
 * mode. The extrapolation is skipped for a component whose last differences
 * are degenerate, the plain iterate being kept for it.
 *
 * The acceleration is run from the `AccelerationTrigger` update (3 by default,
 * minimum 3) and every two updates afterwards. The degeneracy scale is set by
 * the optional `AccelerationEpsilon` parameter (1 by default). The iteration
 * history is left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm
 */
struct SteffensenAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit SteffensenAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  SteffensenAcceleration(const SteffensenAcceleration&) = delete;
  //! \brief do not move
  SteffensenAcceleration(SteffensenAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const SteffensenAcceleration&) -> SteffensenAcceleration&
      = delete;
  //! \brief do not move
  auto operator=(SteffensenAcceleration&&) -> SteffensenAcceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~SteffensenAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief iterate two updates ago
  mfem::Vector st_u0;
  //! \brief previous iterate
  mfem::Vector st_u1;
  //! \brief current iterate
  mfem::Vector st_u2;
  //! \brief update from which the acceleration is active
  int st_trigger = 3;
  //! \brief scale of the underlying iteration tolerance in the guards
  real st_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_STEFFENSENACCELERATION_HXX */