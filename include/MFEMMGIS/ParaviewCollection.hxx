/*!
 * \file   include/MFEMMGIS/ParaviewCollection.hxx
 * \brief  This file declares the `ParaviewCollection` class
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PARAVIEWCOLLECTION_HXX
#define LIB_MFEM_MGIS_PARAVIEWCOLLECTION_HXX

#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"

namespace mfem_mgis {

  /*!
   * \brief a thin wrapper around `mfem::ParaViewDataCollection` reporting the
   * failures of the write operations through the execution context
   *
   * The data format of the underlying collection is set to
   * `mfem::VTKFormat::BINARY`. The mesh and the fields are registered by
   * pointer in the underlying collection: the caller shall keep them alive
   * until the collection is saved for the last time.
   */
  struct MFEM_MGIS_EXPORT ParaviewCollection {
    /*!
     * \brief constructor
     * \param[in] directory_name: name of the output directory
     * \param[in] discretization: finite element discretization used to check
     * the success of the write operations on all the processes
     */
    ParaviewCollection(std::string directory_name,
                       const MeshDiscretization& discretization);
    //! \brief move constructor
    ParaviewCollection(ParaviewCollection&&) noexcept = default;
    //! \brief move assignment
    ParaviewCollection& operator=(ParaviewCollection&&) noexcept = default;
    ParaviewCollection(const ParaviewCollection&) = delete;
    ParaviewCollection& operator=(const ParaviewCollection&) = delete;
    //! \brief destructor
    ~ParaviewCollection() = default;
    /*!
     * \brief set the mesh on which the exported fields are defined
     * \param[in] mesh: mesh
     */
    void SetMesh(mfem::Mesh& mesh);
    /*!
     * \brief enable or disable the high order output
     * \param[in] high_order: if true, the high order output is enabled
     */
    void SetHighOrderOutput(bool high_order);
    /*!
     * \brief register a field to be exported
     * \param[in] name: name of the field in the ParaView file
     * \param[in] field: grid function exporting the field
     */
    void RegisterField(std::string_view name, mfem::GridFunction& field);
    /*!
     * \brief enable or disable the restart mode
     * \param[in] restart: if true, the restart mode is enabled: the exported
     * cycle is appended to the existing collection
     */
    void UseRestartMode(bool restart);
    /*!
     * \brief set the time and the cycle of the exported data and save the
     * collection
     *
     * The write operations may fail on one process only: the success of the
     * saving is checked on all the processes and the failure is reported
     * through the execution context.
     *
     * \return true on success
     * \param[in, out] ctx: execution context
     * \param[in] t: time associated with the exported cycle
     * \param[in] cycle: index of the exported cycle
     */
    [[nodiscard]] bool Save(Context& ctx,
                            const real t,
                            const size_type cycle);

   private:
    //! \brief name of the output directory
    std::string directory;
    //! \brief finite element discretization used to check the write operations
    //! \note the discretization is held by copy: it shares the underlying
    //! implementation with the discretization of the problem
    MeshDiscretization finite_element_discretization;
    //! \brief underlying ParaView data collection
    std::unique_ptr<mfem::ParaViewDataCollection> collection;
  };  // end of struct ParaviewCollection

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_PARAVIEWCOLLECTION_HXX */
