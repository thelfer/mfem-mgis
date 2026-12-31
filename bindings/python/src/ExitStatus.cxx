/*!
 * \file   ExitStatus.cxx
 * \brief  this file declares the python bindings of the `ExitStatus` class
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <pybind11/operators.h>
#include <pybind11/pybind11.h>

#include "MFEMMGIS/ExitStatus.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareExitStatus(py::module_& m) {
    py::class_<ExitStatus> kb{m, "ExitStatus"};
    kb.doc() =
        "exit status of a function or a method.\n"
        "\n"
        "Functions whose result type is monadic and carrying an exit status "
        "are "
        "bound such that recoverable and unrecoverable errors raise "
        "respectively "
        "`RecoverableError` and `UnrecoverableError` exceptions. The status is "
        "returned only for `success` and `unreliableResults`.";
    kb.def_readonly_static("success", &ExitStatus::success)
        .def_readonly_static("unreliableResults",
                             &ExitStatus::unreliableResults)
        .def_readonly_static("recoverableError", &ExitStatus::recoverableError)
        .def_readonly_static("unrecoverableError",
                             &ExitStatus::unrecoverableError)
        .def("shallContinue", &ExitStatus::shallContinue,
             "returns true if the status is either `success` or "
             "`unreliableResults`")
        .def("shallStop", &ExitStatus::shallStop,
             "returns true if the status is either `recoverableError` or "
             "`unrecoverableError`")
        .def(py::self == py::self)
        .def(py::self != py::self);
  }  // end of declareExitStatus

}  // end of namespace mfem_mgis::python