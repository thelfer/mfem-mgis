/*!
 * \file   Core.cxx
 * \brief  this file implements the `_core` python module of the MFEM/MGIS
 * library
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include <string>
#include <vector>

#include <pybind11/pybind11.h>

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {
  void declareVerbosityLevel(py::module_&);
  void declareContext(py::module_&);
  void declareExitStatus(py::module_&);
  void declareNonLinearEvolutionProblem(py::module_&);
  void declareSimulation(py::module_&);

  namespace {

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
    void initializeLibrary() {
      const auto sys = py::module_::import("sys");
      const auto argv = sys.attr("argv").cast<py::list>();
      std::vector<std::string> args;
      std::vector<char*> argv_data;
      const auto n = static_cast<int>(py::len(argv));
      args.reserve(static_cast<std::size_t>(n));
      argv_data.reserve(static_cast<std::size_t>(n) + 1);
      for (auto i = 0; i != n; ++i) {
        args.push_back(py::cast<std::string>(argv[i]));
      }
      for (auto& arg : args) {
        argv_data.push_back(arg.data());
      }
      argv_data.push_back(nullptr);
      auto argc = n;
      auto argv_ptr = argv_data.data();
      mfem_mgis::initialize(argc, argv_ptr);
    }  // end of initializeLibrary

  }  // end of anonymous namespace
}  // end of namespace mfem_mgis::python

PYBIND11_MODULE(_core, m) {
  mfem_mgis::python::initializeLibrary();
  m.doc() = "core definitions of the python bindings of the MFEM/MGIS library";
  py::register_exception<mfem_mgis::python::RecoverableError>(
      m, "RecoverableError", PyExc_RuntimeError);
  py::register_exception<mfem_mgis::python::UnrecoverableError>(
      m, "UnrecoverableError", PyExc_RuntimeError);
  mfem_mgis::python::declareVerbosityLevel(m);
  mfem_mgis::python::declareContext(m);
  mfem_mgis::python::declareExitStatus(m);
  mfem_mgis::python::declareNonLinearEvolutionProblem(m);
  mfem_mgis::python::declareSimulation(m);
}