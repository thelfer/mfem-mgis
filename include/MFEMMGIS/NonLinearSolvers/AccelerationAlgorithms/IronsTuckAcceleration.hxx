/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/IronsTuckAcceleration.hxx
 * \brief  This file declares the `IronsTuckAcceleration` class.
 * \author Thomas Helfer
 * \date   16/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_IRONSTUCKACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_IRONSTUCKACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief Irons-Tuck acceleration of a fixed-point iteration.
 *
 * The classical Tuck-Irons extrapolation of the fixed-point residuals: every
 * two updates, letting r the current residual and dr the difference of the two
 * last residuals, the factor is (r.dr)/(dr.dr) and the accelerated iterate is
 * the current iterate minus this factor times r. Only the residual history is
 * required, which makes it applicable when the iterates are not stored.
 *
 * The acceleration is run from the `AccelerationTrigger` update (2 by default,
 * minimum 2) and every two updates afterwards. The degeneracy scale is set by
 * the optional `AccelerationEpsilon` parameter (1 by default). The iteration
 * history is left untouched across the resolution boundaries.
 *
 * \see AccelerationAlgorithm
 */
struct IronsTuckAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit IronsTuckAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  IronsTuckAcceleration(const IronsTuckAcceleration&) = delete;
  //! \brief do not move
  IronsTuckAcceleration(IronsTuckAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const IronsTuckAcceleration&) -> IronsTuckAcceleration&
      = delete;
  //! \brief do not move
  auto operator=(IronsTuckAcceleration&&) -> IronsTuckAcceleration& = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the resolution boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~IronsTuckAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous residual (updated iterate minus lagged iterate)
  mfem::Vector it_r0;
  //! \brief current residual (updated iterate minus lagged iterate)
  mfem::Vector it_r1;
  //! \brief update from which the acceleration is active
  int it_trigger = 2;
  //! \brief scale of the underlying iteration tolerance in the guards
  real it_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_IRONSTUCKACCELERATION_HXX */