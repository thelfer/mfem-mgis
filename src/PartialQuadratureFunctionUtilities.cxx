/*!
 * \file   src/PartialQuadratureFunctionUtilities.cxx
 * \brief  This file implements the functions declared in
 * `MFEMMGIS/PartialQuadratureFunctionUtilities.hxx`
 * \author Thomas Helfer
 * \date   30/04/2025
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Algorithms.hxx"
#include "MFEMMGIS/QPEvaluator/QPEvaluator.hxx"
#include "MFEMMGIS/PartialQuadratureFunctionUtilities.hxx"

namespace mfem_mgis {

  bool rotateThermodynamicsForcesToGlobalFrame(
      Context &ctx,
      PartialQuadratureFunction &f,
      const Material &m,
      const Material::StateSelection s) noexcept {
    RotatedThermodynamicForcesMatrixQPEvaluator<dynamic_extent> e(m, s);
    return assign(ctx, f, e);
  }  // end of rotateThermodynamicsForces

}  // end of namespace mfem_mgis
