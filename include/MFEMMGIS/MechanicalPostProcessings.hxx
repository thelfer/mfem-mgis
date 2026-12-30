/*!
 * \file   MFEMMGIS/MechanicalPostProcessings.hxx
 * \brief  This file declares functions computing stress based quantities at
 * integration points
 * \author Thomas Helfer
 * \date   22/05/2025
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_MECHANICALPOSTPROCESSINGS_HXX
#define LIB_MFEMMGIS_MECHANICALPOSTPROCESSINGS_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Material.hxx"

namespace mfem_mgis {

  // forward declaration
  struct AbstractBehaviourIntegrator;

#ifdef MGIS_FUNCTION_SUPPORT

  /*!
   * \brief compute the von Mises equivalent stress.
   *
   * \note for finite strain behaviours, the von Mises equivalent stress of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the von Mises stress
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeVonMisesEquivalentStress(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the von Mises equivalent stress.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note for finite strain behaviours, the von Mises equivalent stress of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the von Mises stress
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeVonMisesEquivalentStress(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the von Mises equivalent stress.
   *
   * \note for finite strain behaviours, the von Mises equivalent stress of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] seq: von Mises equivalent stress
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT bool computeVonMisesEquivalentStress(
      Context& ctx,
      PartialQuadratureFunction& seq,
      const Material& m,
      const Material::StateSelection s);

  /*!
   * \brief compute the eigen values of the stress.
   *
   * \note for finite strain behaviours, the eigen values of the
   * Cauchy stress are returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the eigen values of the stress
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeEigenStresses(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the eigen values of the stress.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note for finite strain behaviours, the eigen values of the
   * Cauchy stress are returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the eigen values of the stress
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeEigenStresses(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the eigen values of the stress.
   *
   * \note for finite strain behaviours, the eigen values of the
   * Cauchy stress are returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] svp: eigen values of the stress
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT bool computeEigenStresses(Context& ctx,
                                             PartialQuadratureFunction& svp,
                                             const Material& m,
                                             const Material::StateSelection s);

  /*!
   * \brief compute the first (maximum) eigen value of the stress.
   *
   * \note for finite strain behaviours, the first eigen value of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the first eigen value of the stress
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeFirstEigenStress(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the first (maximum) eigen value of the stress.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note for finite strain behaviours, the first eigen value of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return the first eigen value of the stress
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeFirstEigenStress(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the first (maximum) eigen value of the stress.
   *
   * \note for finite strain behaviours, the first eigen value of the
   * Cauchy stress is returned.
   * \note this function currently does not work in plane stress for finite
   * strain behaviours.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] s1: first eigen value of the stress
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT bool computeFirstEigenStress(
      Context& ctx,
      PartialQuadratureFunction& s1,
      const Material& m,
      const Material::StateSelection s);
  /*!
   * \brief compute the stress in the global frame.
   *
   * \note for finite strain behaviours, the first Piola-Kirchhoff stress
   * tensor is returned.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return the stress in the global frame
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeStressInGlobalFrame(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the stress in the global frame.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note for finite strain behaviours, the first Piola-Kirchhoff stress
   * tensor is returned.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return the stress in the global frame
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeStressInGlobalFrame(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the stress in the global frame.
   *
   * \note for finite strain behaviours, the first Piola-Kirchhoff stress
   * tensor is returned.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] rstress: stress in the global frame
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT bool computeStressInGlobalFrame(
      Context& ctx,
      PartialQuadratureFunction& rstress,
      const Material& m,
      const Material::StateSelection s);

  /*!
   * \brief compute the Cauchy stress in the global frame.
   *
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return the Cauchy stress in the global frame
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeCauchyStressInGlobalFrame(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the Cauchy stress in the global frame.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return the Cauchy stress in the global frame
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction>
  computeCauchyStressInGlobalFrame(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the Cauchy stress in the global frame.
   *
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   * \note this function is only valid for orthotropic behaviours.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] sig: Cauchy stress in the global frame
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT bool computeCauchyStressInGlobalFrame(
      Context& ctx,
      PartialQuadratureFunction& sig,
      const Material& m,
      const Material::StateSelection s);

  /*!
   * \brief compute the Cauchy stress.
   *
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   *
   * \return the Cauchy stress
   * \param[in, out] ctx: execution context
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction> computeCauchyStress(
      Context& ctx,
      const Material& m,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the Cauchy stress.
   *
   * The material is resolved from the behaviour integrator: an error is
   * registered if the behaviour integrator is not associated with a
   * material.
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   *
   * \return the Cauchy stress
   * \param[in, out] ctx: execution context
   * \param[in] bi: behaviour integrator
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  [[nodiscard]] MFEM_MGIS_EXPORT std::optional<PartialQuadratureFunction> computeCauchyStress(
      Context& ctx,
      const AbstractBehaviourIntegrator& bi,
      const Material::StateSelection s = Material::END_OF_TIME_STEP);
  /*!
   * \brief compute the Cauchy stress.
   *
   * \note this function is only valid for finite strain behaviours
   * \note this function currently does not work in plane stress.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[out] sig: Cauchy stress
   * \param[in] m: material
   * \param[in] s: selection of the state considered (beginning of time step,
   * end of time step)
   */
  MFEM_MGIS_EXPORT bool computeCauchyStress(Context& ctx,
                                            PartialQuadratureFunction& sig,
                                            const Material& m,
                                            const Material::StateSelection s);

#endif /* MGIS_FUNCTION_SUPPORT */

}  // namespace mfem_mgis

#endif /* LIB_MFEMMGIS_MECHANICALPOSTPROCESSINGS_HXX */
