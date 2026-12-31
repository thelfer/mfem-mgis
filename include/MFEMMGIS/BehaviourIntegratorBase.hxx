/*!
 * \file   include/MFEMMGIS/BehaviourIntegratorBase.hxx
 * \brief  This file declares the `BehaviourIntegratorBase` class
 * \author Thomas Helfer
 * \date   27/08/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_BEHAVIOURINTEGRATORBASE_HXX
#define LIB_MFEM_MGIS_BEHAVIOURINTEGRATORBASE_HXX

#include <memory>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/QPEvaluator/AbstractQPEvaluator.hxx"
#include "MFEMMGIS/Material.hxx"

namespace mfem_mgis {

  /*!
   * \brief set the reference thermodynamic force amplitudes of the given
   * behaviour integrator if they are set
   *
   * This function is a friend of `BehaviourIntegratorBase` because it is
   * the only client of `setReferenceThermodynamicForceAmplitudes`, which is
   * not part of the public interface defined by
   * `AbstractBehaviourIntegrator`. Its declaration is separated from the
   * friend declaration because an attribute list cannot appear in a friend
   * declaration with clang.
   *
   * \param[in, out] ctx: execution context
   * \param[in] amplitudes: reference thermodynamic force amplitudes
   * \param[in] bi: behaviour integrator
   * \return true on success
   */
  [[nodiscard]] bool setReferenceThermodynamicForceAmplitudes(
      Context& ctx,
      const std::optional<std::map<std::string, real>>& amplitudes,
      const std::unique_ptr<AbstractBehaviourIntegrator>& bi) noexcept;

  /*!
   * \brief base class for behaviour integrators based on MFront
   */
  struct MFEM_MGIS_EXPORT BehaviourIntegratorBase : AbstractBehaviourIntegrator,
                                                    Material {
    [[nodiscard]] const PartialQuadratureSpace& getPartialQuadratureSpace()
        const noexcept override;
    [[nodiscard]] real getTimeIncrement() const noexcept override;
    void setTimeIncrement(const real dt) override;
    [[nodiscard]] bool setup(Context& ctx,
                             const real t,
                             const real dt) noexcept override;
    [[nodiscard]] bool cleanup(Context& ctx) noexcept override;
    void revert() override;
    void update() override;
    [[nodiscard]] bool hasMaterial() const noexcept override;
    OptionalReference<Material> getMaterial(Context& ctx) noexcept override;
    OptionalReference<const Material> getMaterial(
        Context& ctx) const noexcept override;
    void setMacroscopicGradients(std::span<const real> g) override;
    /*!
     * \brief return the weight of the integration point, taking the
     * modelling hypothesis into account
     *
     * Under the axisymmetrical hypotheses, the domain of definition of the
     * behaviour is a solid of revolution whose axis is the z axis: the volume
     * measure is \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S \f$, where \f$ r \f$ is
     * the radius of the integration point, i.e. the first coordinate of its
     * physical position. Under the other hypotheses, the weight is the product
     * of the weight of the integration point and of the jacobian of the
     * element transformation.
     *
     * \param[in] tr: element transformation
     * \param[in] ip: integration point
     * \return the weight of the integration point
     */
    real getIntegrationPointWeight(
        mfem::ElementTransformation& tr,
        const mfem::IntegrationPoint& ip) const noexcept override;
    [[nodiscard]] bool requiresCurrentSolutionForResidualAssembly()
        const noexcept override;
    [[nodiscard]] bool requiresCurrentSolutionForJacobianAssembly()
        const noexcept override;
    [[nodiscard]] bool setMaterialProperty(
        Context& ctx,
        std::string_view name,
        std::shared_ptr<const AbstractQPEvaluator> e,
        const TimeStepStage ts) noexcept override;
    [[nodiscard]] bool setExternalStateVariable(
        Context& ctx,
        std::string_view name,
        std::shared_ptr<const AbstractQPEvaluator> e,
        const TimeStepStage ts) noexcept override;
    [[nodiscard]] bool canComputeReferenceElementaryResidualNorm()
        const noexcept override;
    [[nodiscard]] std::optional<real> computeReferenceElementaryResidualNorm(
        Context& ctx,
        const mfem::FiniteElement& e,
        mfem::ElementTransformation& tr) noexcept override;
    //! \brief destructor
    ~BehaviourIntegratorBase() override;

   protected:
    /*!
     * \brief constructor
     * \param[in] s: quadrature space
     * \param[in] b_ptr: behaviour
     */
    BehaviourIntegratorBase(const PartialQuadratureSpace& s,
                            std::unique_ptr<const Behaviour> b_ptr);
    /*!
     * \brief check that the behaviour is a standard finite strain behaviour
     * or a general behaviour whose only gradient is the deformation
     * gradient, whose only thermodynamic force is the first Piola-Kirchhoff
     * stress and whose only tangent operator block is the derivative of the
     * latter with respect to the former.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     */
    void checkIfAFiniteStrainBehaviourIsDeclared(
        attributes::Throwing throwing) const;
    /*!
     * \brief structure used to describe the expected sizes of the variables
     * of the behaviour
     *
     * \see `checkBehaviourVariablesSizes` for details
     */
    struct CheckBehaviourVariablesSizesArguments {
      //! \brief expected sizes of the gradients
      std::vector<size_type> gradients_sizes;
      //! \brief expected sizes of the thermodynamic forces
      std::vector<size_type> thermodynamic_forces_sizes;
      //! \brief expected sizes of the two variables of each tangent operator
      //! block
      std::vector<std::pair<size_type, size_type>>
          tangent_operator_blocks_sizes;
    };  // end of struct CheckBehaviourVariablesSizesArguments
    /*!
     * \brief check the sizes of the gradients, of the thermodynamic forces
     * and of the tangent operator blocks declared by the behaviour, in this
     * order.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] args: expected sizes
     */
    void checkBehaviourVariablesSizes(
        attributes::Throwing throwing,
        const CheckBehaviourVariablesSizesArguments& args) const;
    /*!
     * \brief check if the behaviour has the expected symmetry.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] s: expected symmetry
     */
    void checkBehaviourSymmetry(attributes::Throwing throwing,
                                const Behaviour::Symmetry s) const;
    /*!
     * \brief check that the integrator hypothesis is the same as the
     * behaviour hypothesis.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] h: integrator hypothesis
     */
    void checkHypothesis(attributes::Throwing throwing,
                         const Hypothesis h) const;
    /*!
     * \brief throw an exception stating that the behaviour type is not the
     * expected one.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] e: error message
     */
    [[noreturn]] void throwInvalidBehaviourType(attributes::Throwing throwing,
                                                const std::string& e) const;
    /*!
     * \brief throw an exception stating that the behaviour kinematic is not the
     * expected one.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] e: error message
     */
    [[noreturn]] void throwInvalidBehaviourKinematic(
        attributes::Throwing throwing, const std::string& e) const;
    /*!
     * \brief throw an exception stating that the behaviour symmetry is not the
     * expected one.
     * \param[in] throwing: dummy attribute to indicate that this function may
     * throw an exception
     * \param[in] e: error message
     */
    [[noreturn]] void throwInvalidBehaviourSymmetry(
        attributes::Throwing throwing, const std::string& e) const;
    /*!
     * \brief integrate the behaviour over the time step
     *
     * If successful, the values of the thermodynamic forces, consistent
     * tangent operator and internal state variables are updated.
     * \return true on success
     * \param[in] ip: local integration point index
     * \param[in] it: integration type
     * \note this method shall be called after having set the gradients.
     */
    virtual bool performsLocalBehaviourIntegration(const size_type ip,
                                                   const IntegrationType it);
    /*!
     * \brief evaluators of the material properties at the beginning of the
     * time step.
     */
    std::map<std::string,
             std::shared_ptr<const AbstractQPEvaluator>,
             std::less<>>
        material_properties_evaluators_bts;
    /*!
     * \brief evaluators of the material properties at the end of the
     * time step.
     */
    std::map<std::string,
             std::shared_ptr<const AbstractQPEvaluator>,
             std::less<>>
        material_properties_evaluators_ets;
    /*!
     * \brief evaluators of the external state variables at the beginning of the
     * time step.
     */
    std::map<std::string,
             std::shared_ptr<const AbstractQPEvaluator>,
             std::less<>>
        external_state_variables_evaluators_bts;
    /*!
     * \brief evaluators of the external state variables at the end of the
     * time step.
     */
    std::map<std::string,
             std::shared_ptr<const AbstractQPEvaluator>,
             std::less<>>
        external_state_variables_evaluators_ets;
    //! \brief workspace
    struct {
      //! \brief array for material properties at the end of the time step
      std::vector<real> mps;
      //! \brief array for external state variables at the beginning of the time
      //! step
      std::vector<real> esvs0;
      //! \brief array for external state variables at the end of the time step
      std::vector<real> esvs1;
      /*!
       * \brief evaluators for the material properties at the end of the time
       * step
       */
      std::vector<std::tuple<size_type, size_type, const real*>> mps_evaluators;
      /*!
       * \brief evaluators for the external state variables at the beginning of
       * the time step
       */
      std::vector<std::tuple<size_type, size_type, const real*>>
          esvs0_evaluators;
      /*!
       * \brief evaluators for the external state variables at the end of
       * the time step
       */
      std::vector<std::tuple<size_type, size_type, const real*>>
          esvs1_evaluators;
      /*!
       * \brief partial quadrature functions resulting from the evaluations of
       * the evaluators associated with material properties at the beginning of
       * the time step
       */
      std::map<std::string, QPEvaluatorResult> pqfcts_mps_bts;
      /*!
       * \brief partial quadrature functions resulting from the evaluations of
       * the evaluators associated with material properties at the end of
       * the time step
       */
      std::map<std::string, QPEvaluatorResult> pqfcts_mps_ets;
      /*!
       * \brief partial quadrature functions resulting from the evaluations of
       * the evaluators associated with external state variables at the
       * beginning of the time step
       */
      std::map<std::string, QPEvaluatorResult> pqfcts_esvs_bts;
      /*!
       * \brief partial quadrature functions resulting from the evaluations of
       * the evaluators associated with external state variables at the end of
       * the time step
       */
      std::map<std::string, QPEvaluatorResult> pqfcts_esvs_ets;
    } wks;  //!< workspace
    //! \brief time increment for the given time step
    real time_increment;

   private:
    /*!
     * \brief set the reference thermodynamic force amplitudes
     *
     * Once these values are set, the behaviour integrator is able to compute
     * the reference elementary residual norm, see
     * `canComputeReferenceElementaryResidualNorm`. The given amplitudes must
     * match thermodynamic forces declared by the behaviour: no unknown
     * thermodynamic force is accepted and at least one amplitude must be
     * provided. The thermodynamic forces that are not provided do not
     * contribute to the reference elementary residual norm.
     *
     * \param[in, out] ctx: execution context
     * \param[in] amplitudes: map stating, for some thermodynamic forces
     * declared by the behaviour, their reference amplitude, which must be
     * positive
     * \return true on success
     */
    [[nodiscard]] bool setReferenceThermodynamicForceAmplitudes(
        Context& ctx, const std::map<std::string, real>& amplitudes) noexcept;
    /*!
     * \brief friend declaration of setReferenceThermodynamicForceAmplitudes,
     * declared above with its documentation
     */
    friend bool setReferenceThermodynamicForceAmplitudes(
        Context& ctx,
        const std::optional<std::map<std::string, real>>& amplitudes,
        const std::unique_ptr<AbstractBehaviourIntegrator>& bi) noexcept;
    /*!
     * \brief reference thermodynamic force amplitudes
     *
     * Maps the name of some thermodynamic forces declared by the behaviour to
     * their reference amplitude. The thermodynamic forces that are not
     * provided do not contribute to the reference elementary residual norm.
     *
     * \note if this map is set, the behaviour integrator is able to compute
     * the reference elementary residual norm, see
     * `canComputeReferenceElementaryResidualNorm`.
     */
    std::optional<std::map<std::string, real>>
        reference_thermodynamic_force_amplitudes;
  };  // end of struct BehaviourIntegratorBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_BEHAVIOURINTEGRATORBASE_HXX */
