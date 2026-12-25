/*!
 * \file   VerbosityLevel.cxx
 * \brief  this file declares the python bindings of the verbosity level
 * facilities of the MFEM/MGIS library
 *
 * The bindings of the functions taking an execution context as first argument
 * showcase the bindings machinery: the wrapped versions hide the context and
 * raise exceptions in case of failure, while the raw versions keep the
 * context visible.
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include <string_view>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MGIS/VerbosityLevel.hxx"

#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareVerbosityLevel(py::module_& m) {
    py::enum_<VerbosityLevel>(m, "VerbosityLevel")
        .value("verboseQuiet", mgis::verboseQuiet)
        .value("verboseLevel0", mgis::verboseLevel0)
        .value("verboseLevel1", mgis::verboseLevel1)
        .value("verboseLevel2", mgis::verboseLevel2)
        .value("verboseLevel3", mgis::verboseLevel3)
        .value("verboseDebug", mgis::verboseDebug)
        .value("verboseFull", mgis::verboseFull);

    m.def(
        "getDefaultVerbosityLevel",
        []() { return mgis::getDefaultVerbosityLevel(); },
        "returns the current default value of the verbosity level");

    void (*set_default_verbosity_level)(const VerbosityLevel) =
        &mgis::setDefaultVerbosityLevel;
    m.def("setDefaultVerbosityLevel", set_default_verbosity_level,
          py::arg("level"), "changes the default level of verbosity");

    // two overloads are exposed: one without context and one with context. In
    // both cases an invalid verbosity level raises an exception.
    def(m, "setDefaultVerbosityLevel",
        static_cast<bool (*)(mgis::Context&, std::string_view)>(
            &mgis::setDefaultVerbosityLevel),
        py::arg("level"),
        "changes the default level of verbosity and the verbosity level of the "
        "given string.\n"
        "\n"
        "An exception is raised if the string does not denote a valid "
        "verbosity "
        "level.");

    // two overloads are exposed: one without context, the context being
    // created internally, and one with context. In both cases an invalid
    // verbosity level raises an exception.
    def(m, "convertToVerbosityLevel", &mgis::convertToVerbosityLevel,
        py::arg("level"),
        "returns the verbosity level associated with the given string.\n"
        "\n"
        "An exception is raised if the string does not denote a valid "
        "verbosity "
        "level.");
  }  // end of declareVerbosityLevel

}  // end of namespace mfem_mgis::python