/*!
 * \file   src/ParaviewCollection.cxx
 * \brief  This file implements the `ParaviewCollection` class
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <utility>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/ParaviewCollection.hxx"

namespace mfem_mgis {

  ParaviewCollection::ParaviewCollection(std::string directory_name,
                                         const MeshDiscretization& discretization)
      : directory(std::move(directory_name)),
        finite_element_discretization(discretization),
        collection(std::make_unique<mfem::ParaViewDataCollection>(
            this->directory)) {
    this->collection->SetDataFormat(mfem::VTKFormat::BINARY);
  }  // end of ParaviewCollection

  void ParaviewCollection::SetMesh(mfem::Mesh& mesh) {
    this->collection->SetMesh(&mesh);
  }  // end of SetMesh

  void ParaviewCollection::SetHighOrderOutput(bool high_order) {
    this->collection->SetHighOrderOutput(high_order);
  }  // end of SetHighOrderOutput

  void ParaviewCollection::RegisterField(std::string_view name,
                                         mfem::GridFunction& field) {
    this->collection->RegisterField(std::string{name}, &field);
  }  // end of RegisterField

  void ParaviewCollection::UseRestartMode(bool restart) {
    this->collection->UseRestartMode(restart);
  }  // end of UseRestartMode

  bool ParaviewCollection::Save(Context& ctx,
                                const real t,
                                const size_type cycle) {
    this->collection->SetCycle(cycle);
    this->collection->SetTime(t);
    this->collection->Save();
    /* the write operations may fail on one process only: the success of the
     * saving is checked on all the processes */
    if (!isTrueOnAllProcesses(
            this->finite_element_discretization,
            this->collection->Error() == mfem::DataCollection::No_Error)) {
      return ctx.registerErrorMessage(
          "unable to write the output directory '" + this->directory + "'");
    }
    return true;
  }  // end of Save

}  // end of namespace mfem_mgis