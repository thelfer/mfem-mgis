/*!
 * \file   MFEMMGIS/L2ProjectionModel.hxx
 * \brief  This file declares the `L2ProjectionModel` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_L2PROJECTIONMODEL_HXX
#define LIB_MFEM_MGIS_L2PROJECTIONMODEL_HXX

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"
#include "MFEMMGIS/ModelBase.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Material;
  struct NonLinearEvolutionProblem;

  /*!
   * \brief a model that computes the L2 projection of an internal state
   * variable of a material and stores the result in an external state
   * variable of the same material.
   *
   * If a characteristic length is provided, the projection is an implicit
   * gradient regularization: for a scalar function \f$f\f$, the projected
   * field \f$\bar{f}\f$ solves
   *
   * \f[
   * \bar{f}-l^{2}\cdot\Delta\bar{f}=f,
   * \f]
   *
   * where \f$l\f$ is the characteristic length. See Peerlings et al. for
   * details.
   *
   * This model is meant to be used as a coupling item of a coupling scheme:
   * the source internal state variable is read at the end of the time step,
   * i.e. after the solve of the model that provides it, and the external
   * state variable is written so that the next solve of the providing model
   * sees the projected field. The coupling scheme iterates until a convergence
   * criterion is satisfied, e.g.
   * `StationaryResultConvergenceCriterion`.
   *
   * \note only sequential computations are supported for now.
   */
  struct MFEM_MGIS_EXPORT L2ProjectionModel : ModelBase {
    //! \brief name of the `Material` parameter
    static const char *const MaterialParameter;
    //! \brief name of the `SourceVariable` parameter
    static const char *const SourceVariableParameter;
    //! \brief name of the `TargetVariable` parameter
    static const char *const TargetVariableParameter;
    //! \brief name of the `CharacteristicLength` parameter
    static const char *const CharacteristicLengthParameter;
    //! \brief name of the `LinearSolver` parameter
    static const char *const LinearSolverParameter;
    //! \brief name of the `LinearSolverParameters` parameter
    static const char *const LinearSolverParametersParameter;
    //! \return a description of the parameters of this model
    [[nodiscard]] static std::map<std::string, std::string>
    getParametersDescription() noexcept;
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] p: non linear evolution problem owning the material. The
     * problem is kept alive by the model
     * \param[in] parameters: parameters
     * \throws std::runtime_error if the parameters are invalid
     */
    L2ProjectionModel(Context &ctx,
                      std::shared_ptr<NonLinearEvolutionProblem> p,
                      const Parameters &parameters);
    /*!
     * \brief copy constructor
     * \note the model is not copyable: it holds move-only members
     */
    L2ProjectionModel(const L2ProjectionModel &) = delete;
    /*!
     * \brief copy assignment operator
     */
    L2ProjectionModel &operator=(const L2ProjectionModel &) = delete;
    /*!
     * \brief move constructor
     * \note the model is not movable: it holds move-only members
     */
    L2ProjectionModel(L2ProjectionModel &&) = delete;
    /*!
     * \brief move assignment operator
     */
    L2ProjectionModel &operator=(L2ProjectionModel &&) = delete;
    //! \return the name of the model, `L2ProjectionModel` by default
    [[nodiscard]] std::string getName() const noexcept override;
    /*!
     * \brief register the target external state variable on the states of
     * the material: this method is called at the beginning of the time step,
     * before the solve of the model providing the source internal state
     * variable, so that the first solve sees the target external state
     * variable
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return true on success
     */
    [[nodiscard]] bool performInitializationTasksAtTheBeginningOfTheTimeStep(
        Context &ctx, const TimeStep &ts) noexcept override;
    /*!
     * \brief compute the L2 projection and store the result in the target
     * external state variable
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return the exit status and, on success, the output of the model: the
     * projected field, stored under the `Field` key
     */
    [[nodiscard]] std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
    computeNextState(Context &ctx, const TimeStep &ts) noexcept override;
    //! \brief destructor
    ~L2ProjectionModel() noexcept override;

   private:
    /*!
     * \brief copy the values of the target external state variable to the
     * states of the material
     * \param[in, out] ctx: execution context
     * \param[in] m: material
     * \return true on success
     */
    [[nodiscard]] bool registerTargetExternalStateVariable(
        Context &ctx, Material &m) noexcept;
    //! \brief problem owning the material
    std::shared_ptr<NonLinearEvolutionProblem> problem;
    //! \brief name of the material
    std::string material_name;
    //! \brief name of the source internal state variable
    std::string source_variable;
    //! \brief name of the target external state variable
    std::string target_variable;
    //! \brief characteristic length of the implicit gradient regularization
    std::optional<real> characteristic_length;
    //! \brief name of the linear solver
    std::string linear_solver_name;
    //! \brief parameters of the linear solver
    Parameters linear_solver_parameters;
    //! \brief result of the projection, built on the first call
    std::optional<L2ProjectionResult<false>> projection_result;
    //! \brief linear solver, built on the first call
    std::optional<LinearSolverHandler> linear_solver;
    //! \brief values of the target external state variable
    std::vector<real> esvg_values;
  };  // end of struct L2ProjectionModel

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_L2PROJECTIONMODEL_HXX */
