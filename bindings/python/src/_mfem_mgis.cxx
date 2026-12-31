/*!
 * \file   _mfem_mgis.cxx
 * \brief  this file implements the `_mfem_mgis` python module of the MFEM/MGIS
 * library
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <vector>

#include <pybind11/pybind11.h>

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareAbstractBehaviourIntegrator(py::module_&);
  void declareCoupling(py::module_&);
  void declareDOFFunction(py::module_&);
  void declareDofCoordinates(py::module_&);
  void declareExitStatus(py::module_&);
  void declareTimeStepStage(py::module_&);
  void declareMechanicalPostProcessings(py::module_&);
  void declareNonLinearEvolutionProblem(py::module_&);
  void declarePartialQuadratureFunction(py::module_&);
  void declarePeriodicNonLinearEvolutionProblem(py::module_&);
  void declareReduce(py::module_&);
  void declareSimulation(py::module_&);
  void declareUnknownsFunction(py::module_&);

  /*!
   * \brief initializes the MFEM/MGIS library
   *
   * The library is initialized when the module is imported: in parallel
   * builds, `mfem_mgis::initialize` calls `MPI_Init`. The arguments of the
   * python interpreter are passed to `mfem_mgis::initialize`, as they are
   * passed to the main function of a C++ program. MPI options consumed by
   * `MPI_Init` only affect this local copy of the arguments: the python
   * list `sys.argv` is left unchanged.
   */
  static void initializeLibrary() {
    const auto sys = pybind11::module_::import("sys");
    const auto argv = sys.attr("argv").cast<pybind11::list>();
    std::vector<std::string> args;
    std::vector<char*> argv_data;
    const auto n = static_cast<int>(pybind11::len(argv));
    args.reserve(static_cast<std::size_t>(n));
    argv_data.reserve(static_cast<std::size_t>(n) + 1);
    for (auto i = 0; i != n; ++i) {
      args.push_back(pybind11::cast<std::string>(argv[i]));
    }
    for (auto& arg : args) {
      argv_data.push_back(arg.data());
    }
    argv_data.push_back(nullptr);
    auto argc = n;
    auto argv_ptr = argv_data.data();
    mfem_mgis::initialize(argc, argv_ptr);
  }  // end of initializeLibrary

}  // end of namespace mfem_mgis::python

PYBIND11_MODULE(_mfem_mgis, m) {
  mfem_mgis::python::initializeLibrary();
  m.doc() = "core definitions of the python bindings of the MFEM/MGIS library";
  pybind11::register_exception<mfem_mgis::python::RecoverableError>(
      m, "RecoverableError", PyExc_RuntimeError);
  pybind11::register_exception<mfem_mgis::python::UnrecoverableError>(
      m, "UnrecoverableError", PyExc_RuntimeError);
  mfem_mgis::python::declareAbstractBehaviourIntegrator(m);
  mfem_mgis::python::declareExitStatus(m);
  /* the time step stage is declared before the mechanical post-processings:
   * the state arguments of the getters default to the values of the
   * enumeration, which are cast to python when the functions are bound. The
   * partial quadrature functions are declared before the functions returning
   * them, so that the signatures shown by `help` hold the python type */
  mfem_mgis::python::declareTimeStepStage(m);
  mfem_mgis::python::declarePartialQuadratureFunction(m);
  mfem_mgis::python::declareMechanicalPostProcessings(m);
  /* the dof coordinates are declared before the non linear evolution problem:
   * they are returned by `getUnknownsCoordinates`, so that the signatures shown by
   * `help` hold the python type */
  mfem_mgis::python::declareDofCoordinates(m);
  /* the unknown field is declared before the non linear evolution problem:
   * it is returned by `getUnknowns`, so that the signatures shown by `help`
   * hold the python type */
  mfem_mgis::python::declareUnknownsFunction(m);
  /* the periodic non linear evolution problem is declared after the non
   * linear evolution problem: it is derived from it */
  mfem_mgis::python::declareNonLinearEvolutionProblem(m);
  mfem_mgis::python::declarePeriodicNonLinearEvolutionProblem(m);
  mfem_mgis::python::declareSimulation(m);
  /* the coupling machinery is declared after the non linear evolution
   * problem: a coupling scheme can host a non linear evolution problem as a
   * model */
  mfem_mgis::python::declareCoupling(m);
  /* the dof function is declared after the coupling machinery: it is built
   * on top of the finite element spaces manager exposed by the physical
   * system */
  mfem_mgis::python::declareDOFFunction(m);
  /* the reduce function is declared after the dof function and the unknowns
   * function: it projects the unknowns on a dof function */
  mfem_mgis::python::declareReduce(m);
}