/*!
 * \file   TimeStepStage.cxx
 * \brief  this file declares the python bindings of the `TimeStepStage`
 * enumeration and of the `bts` and `ets` constants
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <pybind11/pybind11.h>

#include "MFEMMGIS/TimeStepStage.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareTimeStepStage(py::module_& m) {
    py::enum_<TimeStepStage>(m, "TimeStepStage")
        .value("BEGINNING_OF_TIME_STEP", TimeStepStage::BEGINNING_OF_TIME_STEP)
        .value("END_OF_TIME_STEP", TimeStepStage::END_OF_TIME_STEP);

    // bts and ets are aliases for the beginning and the end of the time step
    m.attr("bts") = py::cast(TimeStepStage::BEGINNING_OF_TIME_STEP);
    m.attr("ets") = py::cast(TimeStepStage::END_OF_TIME_STEP);
  }  // end of declareTimeStepStage

}  // end of namespace mfem_mgis::python