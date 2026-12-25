/*!
 * \file   Core.cxx
 * \brief  this file implements the `_core` python module of the MFEM/MGIS
 * library
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include <pybind11/pybind11.h>

#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {
  void declareVerbosityLevel(py::module_&);
  void declareContext(py::module_&);
  void declareExitStatus(py::module_&);
  void declareMaterial(py::module_&);
  void declareFiniteElementDiscretization(py::module_&);
  void declareBoundaryConditions(py::module_&);
  void declareNonLinearEvolutionProblem(py::module_&);
}  // end of namespace mfem_mgis::python

PYBIND11_MODULE(_core, m) {
  m.doc() = "core definitions of the python bindings of the MFEM/MGIS library";
  py::register_exception<mfem_mgis::python::RecoverableError>(
      m, "RecoverableError", PyExc_RuntimeError);
  py::register_exception<mfem_mgis::python::UnrecoverableError>(
      m, "UnrecoverableError", PyExc_RuntimeError);
  mfem_mgis::python::declareVerbosityLevel(m);
  mfem_mgis::python::declareContext(m);
  mfem_mgis::python::declareExitStatus(m);
  mfem_mgis::python::declareMaterial(m);
  mfem_mgis::python::declareFiniteElementDiscretization(m);
  mfem_mgis::python::declareBoundaryConditions(m);
  mfem_mgis::python::declareNonLinearEvolutionProblem(m);
}