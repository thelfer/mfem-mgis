/*!
 * \file   include/MFEMMGIS/VTKExport.hxx
 * \brief  This file declares the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#ifndef LIB_MFEMMGIS_VTKEXPORT_HXX
#define LIB_MFEMMGIS_VTKEXPORT_HXX

#include <string>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  // forward declarations
  struct AbstractNonLinearEvolutionProblem;
  struct ImmutablePartialQuadratureFunctionView;

  /*!
   * \brief export partial quadrature functions to VTK
   *
   * Each function is projected on the nodes of the mesh by an L2 projection,
   * using a linear solver generated from the finite element space of the
   * problem. The projected fields are registered in a
   * `mfem::ParaViewDataCollection` named after \p filename and saved.
   *
   * \note all the functions shall be defined on the same mesh or submesh.
   * \return true on success
   * \param[in, out] ctx: execution context
   * \param[in] p: non linear evolution problem
   * \param[in] fcts: functions to be exported
   * \param[in] names: names of the exported fields: the size of this vector
   * shall be the same as the size of \p fcts
   * \param[in] filename: name of the output file, without extension
   * \param[in] t: time associated with the exported cycle
   * \param[in] cycle: index of the exported cycle
   */
  MFEM_MGIS_EXPORT [[nodiscard]] bool exportToVTK(
      Context& ctx,
      AbstractNonLinearEvolutionProblem& p,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::vector<std::string>& names,
      std::string_view filename,
      const real t = real{},
      const size_type cycle = 0) noexcept;

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_VTKEXPORT_HXX */