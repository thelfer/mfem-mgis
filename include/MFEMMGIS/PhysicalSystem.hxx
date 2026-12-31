/*!
 * \file   MFEMMGIS/PhysicalSystem.hxx
 * \brief  This file declares the `PhysicalSystem` class
 * \date   05/12/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PHYSICALSYSTEM_HXX
#define LIB_MFEM_MGIS_PHYSICALSYSTEM_HXX

#include <memory>
#include <string>
#include <vector>
#include <functional>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ExitStatus.hxx"
#include "MFEMMGIS/ComputeNextStateOutput.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/FiniteElementSpacesManager.hxx"

namespace mfem_mgis {

  // forward declarations
  struct TimeStep;
  struct Parameters;
  struct AbstractCouplingScheme;
  struct AbstractModel;
  struct AbstractPostProcessing;

  /*!
   * \brief the physical system class is meant to gather all the
   * information required to describe the evolution of a physical
   * system over a time step.
   */
  struct MFEM_MGIS_EXPORT PhysicalSystem {
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] parameters: parameters
     *
     * The mesh discretization and the finite element spaces manager are built
     * from the parameters: the latter requires the finite element collection
     * parameters (`FiniteElementFamily` and `FiniteElementOrder`), which
     * default to `H1` and 1.
     */
    PhysicalSystem(Context &ctx, const Parameters &parameters);
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh discretization the finite element spaces manager is
     * built on
     * \param[in] parameters: finite element collection parameters
     *
     * \note the finite element spaces manager is built on top of the given
     * mesh discretization
     */
    PhysicalSystem(Context &ctx,
                   const MeshDiscretization &m,
                   const Parameters &parameters = Parameters{});
    /*!
     * \return a description of the physical system
     * \param[in, out] ctx: execution context
     * \param[in] b: boolean being the default value for information requests.
     * \param[in] parameters: dictionary used to parametrize the output.
     *
     * This dictionary is meant to contain boolean values corresponding
     * to information requests. The default value of the boolean is given by the
     * `b` parameter.
     */
    std::optional<std::string> describe(
        Context& ctx,
        const bool b,
        const Parameters& parameters) const noexcept;
    //! \return the mesh discretization
    MeshDiscretization getMeshDiscretization() const noexcept;
    /*!
     * \return the finite element spaces manager of the physical system
     * \note the finite element discretizations of the problems and of the
     * models composing the physical system shall be built on top of this
     * manager
     */
    [[nodiscard]] FiniteElementSpacesManager getFiniteElementSpacesManager()
        const noexcept;
    //! \return if the coupling scheme is defined
    bool isCouplingSchemeDefined() const noexcept;
    /*!
     * \brief set the coupling scheme
     * \param[in, out] ctx: execution context
     * \param[in]  c: coupling scheme.
     * \return true on success
     */
    [[nodiscard]] bool setCouplingScheme(
        Context& ctx, std::shared_ptr<AbstractCouplingScheme> c) noexcept;
    //     /*
    //      * \brief set the coupling scheme
    //      * \param[in, out] ctx: execution context
    //      * \param[in] n: name of the coupling scheme
    //      * \param[in] p: parameters used to initialize the coupling scheme
    //      * \return true on success
    //      */
    //     [[nodiscard]] bool setCouplingScheme(Context &,
    //                                          std::string_view,
    //                                          const Parameters &) noexcept;
    /*!
     * \brief set the unique model. This method sets a default
     * coupling scheme that only calls this model once (per time step).
     *
     * \param[in, out] ctx: execution context
     * \param[in]  m: model.
     * \return true on success
     */
    [[nodiscard]] bool setModel(Context& ctx,
                                std::shared_ptr<AbstractModel> m) noexcept;
    //     /*
    //      * \brief set the unique model. This method sets a default
    //      * coupling scheme that calls this model once per time step.
    //      *
    //      * \param[in, out] ctx: execution context
    //      * \param[in] n: name of the model
    //      * \param[in] p: parameters used to initialize the model
    //      * \return true on success
    //      */
    //     [[nodiscard]] bool setModel(Context &,
    //                                 std::string_view,
    //                                 const Parameters &) noexcept;
    /*!
     * \brief add a new post-processing
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the post-processing
     * \param[in] parameters: parameters passed to the post-processing
     * \return false, this method is not implemented yet
     */
    [[nodiscard]] bool addPostProcessing(Context& ctx,
                                         std::string_view n,
                                         const Parameters& parameters) noexcept;
    /*!
     * \brief add a new post-processing
     * \param[in, out] ctx: execution context
     * \param[in] p: post-processing
     * \return true on success
     */
    [[nodiscard]] bool addPostProcessing(
        Context& ctx, std::shared_ptr<AbstractPostProcessing> p) noexcept;
    /*!
     * \brief update loadings.
     *
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return true on success
     *
     * \note This method must be called at the beginning of the time step.
     * \note loadings are not handled yet: this method does nothing.
     */
    [[nodiscard]] bool updateLoadingsAtTheBeginningOfTheTimeStep(
        Context& ctx, const TimeStep& ts) noexcept;
    /*!
     * \brief perform initialization tasks.
     *
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return true on success
     *
     * \note this method shall be called after
     * `updateLoadingsAtTheBeginningOfTheTimeStep`
     * \note this method shall be called before `computeNextState`
     */
    [[nodiscard]] bool performInitializationTasksAtTheBeginningOfTheTimeStep(
        Context& ctx, const TimeStep& ts) noexcept;
    /*!
     * \brief this method is called at the beginning of a time step to determine
     * a suitable time increment.
     *
     * \return the next time increment.
     * \param[in, out] ctx: execution context
     * \param[in] t: current time in the temporal sequence
     * \param[in] te: end of the temporal sequence
     */
    [[nodiscard]] std::optional<real> getNextTimeIncrement(
        Context& ctx, const real t, const real te) const noexcept;
    /*!
     * \brief compute the next state
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \return the exit status and, if available, the outputs of the
     * coupling scheme
     *
     * \note this method shall be called after
     * `performInitializationTasksAtTheBeginningOfTheTimeStep`
     * \note this method shall be called before `update`
     */
    std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
    computeNextState(Context& ctx, const TimeStep& ts) noexcept;
    /*!
     * \brief execute post-processings at the beginning of the simulation. For
     * instance, this method may display the initial values of the state
     * variables.
     *
     * \param[in, out] ctx: execution context
     * \param[in] t: initial time
     * \return true on success
     */
    [[nodiscard]] bool executeInitialPostProcessingTasks(Context& ctx,
                                                         const real t) noexcept;
    /*!
     * \brief execute post-processings at the end of a time step, after
     * convergence.
     *
     * \param[in, out] ctx: execution context
     * \param[in] ts: description of the time step
     * \param[in] b: boolean stating if the time at the end of the time
     * step is a post-processing time.
     * \return true on success
     */
    [[nodiscard]] bool executePostProcessingTasks(Context& ctx,
                                                  const TimeStep& ts,
                                                  const bool b);
    /*!
     * \brief update the system
     *
     * This method shall be called after `computeNextState`
     *
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] bool update(Context& ctx) noexcept;
    /*!
     * \brief revert the system to its state at the beginning of the time step
     * \param[in, out] ctx: execution context
     * \return true on success
     */
    [[nodiscard]] bool revert(Context& ctx) noexcept;
    //! \brief destructor
    ~PhysicalSystem() noexcept;

   private:
    //! \brief finite element spaces manager of the physical system
    FiniteElementSpacesManager fespaces_manager;
    //! \brief coupling scheme
    std::shared_ptr<AbstractCouplingScheme> coupling_scheme;
    //! \brief list of registered post processing
    std::vector<std::shared_ptr<AbstractPostProcessing>> post_processings;
  };  // end of class PhysicalSystem

#ifdef MFEM_USE_MPI

  /*!
   * \return the MPI communicator associated with the physical system
   * \param[in] ps: physical system
   *
   * \note If a sequential computation is described, `MPI_COMM_WORLD` is
   * returned.
   */
  MFEM_MGIS_EXPORT [[nodiscard]] MPI_Comm getMPICommunicator(
      const PhysicalSystem& ps) noexcept;
  /*!
   * \return if the current process is the main one (the process of rank 0)
   * \param[in] ps: physical system
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool isMainProcess(
      const PhysicalSystem& ps) noexcept;

#endif /* LIB_MFEM_MGIS_PHYSICALSYSTEM_HXX */

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_PHYSICAL_SYSTEM_HXX */
