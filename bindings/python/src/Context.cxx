/*!
 * \file   Context.cxx
 * \brief  this file declares the python bindings of the `Context` class
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include <pybind11/pybind11.h>

#include "MFEMMGIS/Config.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareContext(py::module_& m) {
    py::class_<Context> kb{m, "Context"};
    kb.doc() =
        "execution context, used to gather information about the execution of "
        "the functions of the MFEM/MGIS library: error messages, logs and "
        "profiling data.\n"
        "\n"
        "Most functions of the MFEM/MGIS library create a temporary context "
        "when "
        "they are called from python. This class can thus only be useful to "
        "call the functions binding the context explicitly or to control the "
        "verbosity level and the profiling.";
    // the methods inherited from `ErrorBacktrace` are bound through lambdas:
    // most versions of pybind11 do not bind the `noexcept` methods of an
    // unexposed base class properly
    kb.def(py::init<>())
        .def(
            "getVerbosityLevel",
            [](const Context& self) { return self.getVerbosityLevel(); },
            "returns the current verbosity level")
        .def("setVerbosityLevel", &Context::setVerbosityLevel,
             py::arg("verbosity"), "changes the verbosity level")
        .def("enableProfiling", &Context::enableProfiling, py::arg("enabled"),
             "enables or disables the profiling.\n"
             "\n"
             "When profiling is disabled, profiling sections introduce almost "
             "no "
             "overhead.")
        .def("isProfilingEnabled", &Context::isProfilingEnabled,
             "returns true if profiling is enabled, false otherwise")
        .def("getErrorMessage",
             static_cast<std::string (Context::*)(bool)>(
                 &Context::getErrorMessage),
             py::arg("clear") = true,
             "returns the registered error messages.\n"
             "\n"
             "If `clear` is true, the error messages are cleared.")
        .def(
            "getRawErrorMessage",
            [](Context& self, const bool clear) {
              return self.getRawErrorMessage(clear);
            },
            py::arg("clear") = true,
            "returns the registered error messages without the decoration "
            "(file name, function name, line number).\n"
            "\n"
            "If `clear` is true, the error messages are cleared.")
        .def(
            "empty", [](const Context& self) { return self.empty(); },
            "returns true if the list of registered error messages is empty")
        .def(
            "clearErrorMessages",
            [](Context& self) { self.clearErrorMessages(); },
            "removes the registered error messages")
        .def("resetLogStream", &Context::resetLogStream,
             "resets the default log stream")
        .def("disableLogStream", &Context::disableLogStream,
             "disables the log stream by creating a no-op output stream");
  }  // end of declareContext

}  // end of namespace mfem_mgis::python