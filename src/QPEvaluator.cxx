/*!
 * \file   src/QPEvaluator.cxx
 * \brief  This file implements the functions declared in
 * `MFEMMGIS/QPEvaluator/QPEvaluator.hxx`
 * \author Thomas Helfer
 * \date   29/04/2025
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/QPEvaluator/QPEvaluator.hxx"

namespace mfem_mgis {

  RotationMatrixQPEvaluator::RotationMatrixQPEvaluator(const Material& m)
      : material(m) {
    raise_if(
        this->material.b.symmetry != mgis::behaviour::Behaviour::ORTHOTROPIC,
        "material is not orthotropic");
  }

  bool RotationMatrixQPEvaluator::check(AbstractErrorHandler& eh) const {
    if (this->material.b.symmetry != mgis::behaviour::Behaviour::ORTHOTROPIC) {
      return eh.registerErrorMessage("material is not orthotropic");
    }
    return true;
  }  // end of check

  const PartialQuadratureSpace&
  RotationMatrixQPEvaluator::getPartialQuadratureSpace() const {
    return this->material.getPartialQuadratureSpace();
  }

}  // end of namespace mfem_mgis
