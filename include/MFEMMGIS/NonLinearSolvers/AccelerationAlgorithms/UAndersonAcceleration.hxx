/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/UAndersonAcceleration.hxx
 * \brief  This file declares the `UAndersonAcceleration` class.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_UANDERSONACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_UANDERSONACCELERATION_HXX

#include <memory>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

  struct UAndersonAccelerationImpl;

/*!
 * \brief Anderson acceleration of a fixed-point iteration (the UAnderson
 * variant of the Cast3M solver).
 *
 * The algorithm stores a bounded history of the iterates and of the updates
 * of the fixed-point map. Once enough iterates are stored, the next iterate
 * is a linear combination of the stored iterates, the weights being chosen so
 * that the norm of the linear combination of the updates is minimal (a
 * Gram-Schmidt process on the covariance matrix of the updates, with a
 * degeneracy safeguard). The combination is run every `alMax` iterations and
 * the plain iterate is propagated in between (the alternance), which keeps
 * the acceleration robust during the transients.
 *
 * The history is reset at the beginning of each time step. The method order
 * (the number of stored iterates combined, `AndersonMethodOrder`, 4 by default)
 * and the alternance order (the mixing period, `AndersonAlternance`, 2 by
 * default) are read from the parameters of the friction model.
 *
 * \see AccelerationAlgorithm and CrossSecantAcceleration
 */
struct UAndersonAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the friction model; the
   * optional `AndersonMethodOrder` and `AndersonAlternance` keys set the method
   * order and the alternance order, the defaults being used when they are
   * absent. The caller is responsible for validating them
   */
  explicit UAndersonAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  UAndersonAcceleration(const UAndersonAcceleration&) = delete;
  //! \brief do not move
  UAndersonAcceleration(UAndersonAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const UAndersonAcceleration&) -> UAndersonAcceleration&
      = delete;
  //! \brief do not move
  auto operator=(UAndersonAcceleration&&) -> UAndersonAcceleration& = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief reset the iteration history (beginning of a time step)
  void reset() noexcept override;
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~UAndersonAcceleration() override;

 protected:
  //! \brief the Anderson core
  std::unique_ptr<UAndersonAccelerationImpl> core;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_UANDERSONACCELERATION_HXX */