/*!
 * \file   NonLinearEvolutionProblem.cxx
 * \brief  this file declares the python bindings of the
 * `NonLinearEvolutionProblem` class
 *
 * Only the methods taking parameters are exposed, not the methods taking an
 * object already created, such as the various `addBoundaryCondition` overloads
 * taking a boundary condition. The base class
 * `AbstractNonLinearEvolutionProblem` is not exposed.
 * \author Thomas Helfer
 * \date   20/12/2026
 */

#include "MFEMMGIS/PythonBindings.hxx"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <string>
#include <string_view>

#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareNonLinearEvolutionProblem(py::module_& m) {
    py::class_<NonLinearEvolutionProblem> cls{m, "NonLinearEvolutionProblem"};
    cls.doc() =
        "class for solving non linear evolution problems.\n"
        "\n"
        "The problem is initialized from a set of parameters, passed as a "
        "dictionary or as keyword arguments. The most common parameters are:\n"
        "\n"
        "- `Parallel` (bool): whether a parallel computation is to be "
        "performed;\n"
        "- `MeshFileName` (str): mesh file;\n"
        "- `FiniteElementFamily` (str): finite element family, `H1` by "
        "default;\n"
        "- `FiniteElementOrder` (int): polynomial approximation order;\n"
        "- `Hypothesis` (str): modelling hypothesis, required.";

    // constructor without context: the parameters are passed as a dictionary
    cls.def(py::init([](const Parameters& p) -> NonLinearEvolutionProblem* {
              mgis::Context ctx;
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            py::arg("params"),
            "initializes the problem from a dictionary of parameters");

    // constructor without context: the parameters are passed as keyword
    // arguments
    cls.def(py::init([](py::kwargs kwargs) -> NonLinearEvolutionProblem* {
              auto p = detail::convertKwargsToParameters(kwargs);
              mgis::Context ctx;
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            "initializes the problem from keyword arguments");

    // constructor with context: the context is passed explicitly and the
    // parameters are passed as a dictionary
    cls.def(py::init([](mgis::Context& ctx,
                        const Parameters& p) -> NonLinearEvolutionProblem* {
              return new NonLinearEvolutionProblem(ctx, p);
            }),
            py::arg("ctx"), py::arg("params"),
            "initializes the problem from a dictionary of parameters and an "
            "explicit context");

    // sets the parameters of the non linear solver
    def(cls, "setSolverParameters",
        &NonLinearEvolutionProblem::setSolverParameters, py::arg("params"),
        "sets the parameters of the non linear solver");

    // adds a uniform Dirichlet boundary condition defined by parameters. This
    // is the parameter-based alternative to the addBoundaryCondition methods,
    // which take a boundary condition object and are not exposed.
    def(cls, "addUniformDirichletBoundaryCondition",
        &NonLinearEvolutionProblem::addUniformDirichletBoundaryCondition,
        py::arg("params"),
        "adds a uniform Dirichlet boundary condition defined by parameters");

    // returns the identifier of the material described by the given parameter,
    // i.e. by its index or by its name. The material descriptor is transparent
    // in python: an integer or a string is accepted.
    def(cls, "getMaterialIdentifier",
        &NonLinearEvolutionProblem::getMaterialIdentifier, py::arg("material"),
        "returns the identifier of the material described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifier of the boundary described by the given parameter,
    // i.e. by its index or by its name
    def(cls, "getBoundaryIdentifier",
        &NonLinearEvolutionProblem::getBoundaryIdentifier, py::arg("boundary"),
        "returns the identifier of the boundary described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifiers of the materials described by the given parameter
    def(cls, "getMaterialsIdentifiers",
        &NonLinearEvolutionProblem::getMaterialsIdentifiers,
        py::arg("material"),
        "returns the identifiers of the materials described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the identifiers of the boundaries described by the given
    // parameter
    def(cls, "getBoundariesIdentifiers",
        &NonLinearEvolutionProblem::getBoundariesIdentifiers,
        py::arg("boundary"),
        "returns the identifiers of the boundaries described by the given "
        "parameter, i.e. by its index or by its name");

    // returns the number of behaviour integrators assigned to the material
    // described by the given parameter
    def(cls, "getNumberOfBehaviourIntegrators",
        &NonLinearEvolutionProblem::getNumberOfBehaviourIntegrators,
        py::arg("material"),
        "returns the number of behaviour integrators assigned to the material "
        "described by the given parameter, i.e. by its index or by its name");

  }  // end of declareNonLinearEvolutionProblem

}  // end of namespace mfem_mgis::python