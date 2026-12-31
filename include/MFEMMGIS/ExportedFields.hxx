/*!
 * \file   include/MFEMMGIS/ExportedFields.hxx
 * \brief  This file declares the `ExportedField` structure and the
 * `getExportedFields` and `checkExportedFields` functions
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_EXPORTEDFIELDS_HXX
#define LIB_MFEM_MGIS_EXPORTEDFIELDS_HXX

#include <optional>
#include <set>
#include <string>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"

namespace mfem_mgis {

  /*!
   * \brief field to be exported, made of all the functions sharing the same
   * name, which are defined on distinct materials (or boundaries)
   */
  struct ExportedField {
    //! \brief name of the field
    std::string name;
    //! \brief functions defining the field
    std::vector<ImmutablePartialQuadratureFunctionView> functions;
    //! \brief names of the materials (or boundaries) on which the field is
    //! defined. Filled by `checkExportedFields` and `getExportedFields`
    std::set<std::string> locations;
  };  // end of struct ExportedField

  /*!
   * \brief compute the locations of the given fields and check their
   * consistency
   *
   * The functions of a field shall be defined on distinct materials (or
   * boundaries), and all the fields shall be defined on the same materials
   * (or boundaries), since a data collection holds a unique mesh.
   *
   * \param[in, out] ctx: execution context
   * \param[in, out] fields: fields to be checked. Their locations are filled
   * in place.
   * \return the checked fields, or nothing on failure
   */
  MFEM_MGIS_EXPORT [[nodiscard]]
      std::optional<std::vector<ExportedField>> checkExportedFields(
          Context& ctx, std::vector<ExportedField> fields) noexcept;

  /*!
   * \brief gather the given functions by name
   *
   * The functions sharing the same name define a unique field: they shall be
   * defined on distinct materials (or boundaries). The fields are returned
   * in the order in which their names appear and are checked by
   * `checkExportedFields`.
   *
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported. They shall hold a name
   * \return the fields to be exported, or nothing on failure
   */
  MFEM_MGIS_EXPORT [[nodiscard]]
      std::optional<std::vector<ExportedField>> getExportedFields(
          Context& ctx,
          const std::vector<ImmutablePartialQuadratureFunctionView>&
              fcts) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_EXPORTEDFIELDS_HXX */
