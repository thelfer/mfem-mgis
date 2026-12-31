/*!
 * \file   include/MFEMMGIS/VTKExport.hxx
 * \brief  This file declares the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_VTKEXPORT_HXX
#define LIB_MFEM_MGIS_VTKEXPORT_HXX

#include <string>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct DOFFunction;
  struct ImmutablePartialQuadratureFunctionView;
  struct Parameters;

  /*!
   * \brief export partial quadrature functions to VTK
   *
   * Each field is named after the functions defining it: the export fails if a
   * function has no name. The functions sharing the same name, which shall be
   * defined on distinct materials (or boundaries), define a unique field. The
   * functions are mapped onto the nodes of the mesh using the strategy given by
   * the `Method` parameter:
   *
   * - `AveragingAtNodes`: the functions are interpolated at the nodes of
   *   each element without solving any linear system, using the same
   *   strategy as `ParaviewExportIntegrationPointResultsAtNodes`;
   *
   * - `L2Projection`: the functions are projected on the nodes of the mesh by
   *   a continuous L2 projection, using the linear solver given by the
   *   `LinearSolver` parameter (defaults to `CGSolver`) and the parameters
   *   given by the `LinearSolverParameters` parameter.
   *
   * The fields are registered in a `mfem::ParaViewDataCollection` and saved
   * in the directory given by the `OutputDirectory` parameter.
   *
   * The following parameters are supported:
   *
   * - `OutputDirectory` (string): name of the output directory holding the
   *   collection and its root file. This parameter is required;
   * - `Method` (string): the export strategy: `AveragingAtNodes` (default)
   *   or `L2Projection`;
   * - `LinearSolver` (string): name of the linear solver factory used by the
   *   L2 projection (default: `CGSolver`);
   * - `LinearSolverParameters` (parameters): parameters passed to the linear
   *   solver (defaults to a relative tolerance of 1e-12, a null absolute
   *   tolerance and 1000 maximum iterations);
   * - `Time` (real): time associated with the exported cycle (default: 0);
   * - `Cycle` (integer): index of the exported cycle (default: 0);
   * - `Append` (boolean): if false (default), a new collection is written: it
   *   refers to the data of the current call only. The other files of the
   *   output directory are left unchanged. If true, the existing collection is
   *   appended to and the `Time` and `Cycle` parameters are required. The
   *   cycles of the existing data whose time is greater than or equal to the
   *   time to be saved are removed from the collection. MFEM requires that
   *   the cycle to be saved is larger than the cycles of the existing data
   *   whose time is smaller than the time to be saved, and this condition
   *   is verified beforehand so that a violation is reported as a clean
   *   error instead of aborting the process.
   *
   * \note all the fields shall be defined on the same materials (or
   * boundaries). The fields are exported on a submesh if those materials do not
   * cover the whole mesh.
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported
   * \param[in] params: parameters driving the export
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool exportToVTK(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Parameters& params) noexcept;

  /*!
   * \brief export dof functions to VTK
   *
   * This overload is the dof counterpart of the overload above: each field is
   * named after the functions defining it: the export fails if a function has
   * no name, see `DOFFunction::setName`. The functions sharing the same name,
   * which shall be defined on distinct materials, define a unique field.
   *
   * The values of a dof function are the values at the degrees of freedom:
   * for an H1 discretization, the degrees of freedom are the nodes of the
   * mesh, hence the values are already the values at the nodes and no
   * projection is performed: both export strategies give the same result and
   * the linear solver parameters are ignored. The degrees of freedom which
   * are not covered by the functions are exported as zero.
   *
   * \note functions defined on materials are exported on the whole mesh.
   * Functions defined on boundaries are exported on a submesh made of the
   * exported boundaries: since the values of a boundary-anchored dof function
   * are the values at the boundary true degrees of freedom, which are the
   * boundary vertices for a first-order discretization, exporting such
   * functions requires a first-order discretization.
   * \note functions defined on materials and on boundaries cannot be mixed in
   * a single call.
   * \note parallel computations are not supported.
   *
   * The parameters are the ones of the overload above, except `Method`,
   * `LinearSolver` and `LinearSolverParameters`, which are validated but have
   * no effect, and `OutputDirectory`, `Time`, `Cycle` and `Append`, which
   * behave the same way.
   *
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported
   * \param[in] params: parameters driving the export
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool exportToVTK(
      Context& ctx, const std::vector<DOFFunction>& fcts,
      const Parameters& params) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_VTKEXPORT_HXX */
