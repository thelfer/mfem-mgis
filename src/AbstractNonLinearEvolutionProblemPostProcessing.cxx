/*!
 * \file   src/AbstractNonLinearEvolutionProblemPostProcessing.cxx
 * \brief  This file implements the
 * `AbstractNonLinearEvolutionProblemPostProcessing` class
 * \author Thomas Helfer
 * \date   08/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/AbstractNonLinearEvolutionProblemPostProcessing.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  AbstractNonLinearEvolutionProblemPostProcessing<
      true>::~AbstractNonLinearEvolutionProblemPostProcessing() noexcept = default;

#endif /* MFEM_USE_MPI */

  AbstractNonLinearEvolutionProblemPostProcessing<
      false>::~AbstractNonLinearEvolutionProblemPostProcessing() noexcept = default;

}  // end of namespace mfem_mgis
