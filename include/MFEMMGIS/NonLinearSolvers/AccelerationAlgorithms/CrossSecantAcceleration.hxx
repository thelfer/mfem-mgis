/*!
 * \file   MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/CrossSecantAcceleration.hxx
 * \brief  This file declares the `CrossSecantAcceleration` class.
 * \author Thomas Helfer
 * \date   15/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSSECANTACCELERATION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSSECANTACCELERATION_HXX

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"

namespace mfem_mgis {

/*!
 * \brief crossed secant acceleration of a fixed-point iteration.
 *
 * This is the vector secant acceleration of Ramière, also known as dynamic
 * Aitken relaxation: the scalar relating the update of the iterates to the
 * update of the fixed-point residuals is used to relax the update, so that
 * the accelerated residual decreases even when the plain iteration diverges
 * locally. Applied to the unprojected Uzawa scheme it reduces to the
 * Barzilai-Borwein method.
 *
 * At each call the previous and current iterates and residuals are stored.
 * Once the trigger iteration is reached, letting du and dr the differences of
 * the two last iterates and residuals, the acceleration factor is the
 * least-squares ratio (du.dr)/(dr.dr) and the accelerated reaction is the
 * current reaction minus this factor times the current residual. The
 * acceleration is skipped when the residual difference is degenerate.
 *
 * The iteration history is deliberately left untouched across the time step
 * boundaries: the reaction is warm started across the time steps and carries
 * the friction history, so the last residuals of a step are a valid starting
 * point for the next one.
 *
 * \see AccelerationAlgorithm and UAndersonAcceleration
 */
struct CrossSecantAcceleration final : AccelerationAlgorithm {
  /*!
   * \brief constructor
   * \param[in] model_parameters: the parameters of the model owning the
   * fixed-point iteration; the optional `AccelerationTrigger` and
   * `AccelerationEpsilon` keys set the trigger and the degeneracy scale, the
   * defaults being used when they are absent. The caller is responsible for
   * validating them
   */
  explicit CrossSecantAcceleration(const Parameters& model_parameters);
  //! \brief do not copy
  CrossSecantAcceleration(const CrossSecantAcceleration&) = delete;
  //! \brief do not move
  CrossSecantAcceleration(CrossSecantAcceleration&&) = delete;
  //! \brief do not copy
  auto operator=(const CrossSecantAcceleration&) -> CrossSecantAcceleration&
      = delete;
  //! \brief do not move
  auto operator=(CrossSecantAcceleration&&) -> CrossSecantAcceleration&
      = delete;
  [[nodiscard]] std::string get_name() const override;
  //! \brief the history is left untouched across the time step boundaries
  void reset() noexcept override {
  }
  void execute(const mfem::Vector& lambda, const mfem::Vector& lambda_new,
               mfem::Vector& lambda_acc, size_type iter) override;
  //! \brief destructor
  ~CrossSecantAcceleration() override;

 protected:
  //! \brief allocate and zero the history vectors
  void initialize(int psz);
  //! \brief previous iterate (return-mapped reaction)
  mfem::Vector csa_u0;
  //! \brief current iterate (return-mapped reaction)
  mfem::Vector csa_u1;
  //! \brief difference of the two last iterates
  mfem::Vector csa_du;
  //! \brief previous residual (current reaction minus lagged reaction)
  mfem::Vector csa_r0;
  //! \brief current residual (current reaction minus lagged reaction)
  mfem::Vector csa_r1;
  //! \brief difference of the two last residuals
  mfem::Vector csa_dr;
  //! \brief iteration from which the acceleration is active
  int csat = 2;
  //! \brief scale of the underlying iteration tolerance in the guards
  real cs_epsilon = 1.0;
};

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ACCELERATIONALGORITHMS_CROSSSECANTACCELERATION_HXX */