/*!
 * \file   BoundaryConditions.cxx
 * \brief  this file declares the python bindings of the boundary condition
 * classes of the MFEM/MGIS library
 *
 * The boundary conditions are exposed so that they can be created from python
 * and passed to the `addBoundaryCondition` method of a
 * `NonLinearEvolutionProblem`. The classes taking a loading evolution, i.e. a
 * function of the time returning the imposed value, accept a python callable.
 *
 * The `FiniteElementDiscretization` class is also declared here because it is
 * required to build the boundary conditions. It is exposed as an opaque class
 * and instances are obtained through the `getFiniteElementDiscretization`
 * method of a `NonLinearEvolutionProblem`.
 * \author Thomas Helfer
 * \date   25/12/2026
 */

#include "MFEMMGIS/PythonBindings.hxx"

#include <functional>
#include <string_view>
#include <utility>

#include <pybind11/pybind11.h>
#include <pybind11/functional.h>

#include "MFEMMGIS/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareFiniteElementDiscretization(py::module_& m) {
    py::class_<mfem_mgis::FiniteElementDiscretization> cls{
        m, "FiniteElementDiscretization"};
    cls.doc() =
        "class describing the finite element discretization of a problem.\n"
        "\n"
        "This class is opaque: it is only used to build the boundary "
        "conditions. Instances are obtained through the "
        "`getFiniteElementDiscretization` method of a "
        "`NonLinearEvolutionProblem`.";
  }  // end of declareFiniteElementDiscretization

  void declareBoundaryConditions(py::module_& m) {
    // declareFiniteElementDiscretization must have been called before, because
    // the boundary conditions constructors take a FiniteElementDiscretization
    // reference. The classes are registered with the smart holder, so that
    // instances can be passed to the addBoundaryCondition methods, which take
    // std::unique_ptr arguments
    py::class_<mfem_mgis::AbstractBoundaryCondition, py::smart_holder> abc{
        m, "AbstractBoundaryCondition"};
    abc.doc() =
        "base class describing a boundary condition that does not impose the "
        "values of the unknowns";

    py::class_<mfem_mgis::AbstractDirichletBoundaryCondition, py::smart_holder>
        adbc{m, "AbstractDirichletBoundaryCondition"};
    adbc.doc() =
        "base class describing a boundary condition that imposes the values of "
        "the unknowns";

    py::class_<mfem_mgis::UniformDirichletBoundaryCondition,
               mfem_mgis::AbstractDirichletBoundaryCondition, py::smart_holder>
        udbc{m, "UniformDirichletBoundaryCondition"};
    udbc.doc() =
        "class describing a uniform Dirichlet boundary condition, i.e. a "
        "boundary condition imposing the same value to all the degrees of "
        "freedom of a given component on a set of boundaries.\n"
        "\n"
        "The imposed value is given by a callable taking the time as argument "
        "and returning the imposed value. When no callable is provided, the "
        "imposed value is zero.";
    udbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&, size_type,
                 size_type>(),
        py::arg("fed"), py::arg("boundary"), py::arg("component"),
        "builds a boundary condition imposing zero to the given component on "
        "the boundary whose identifier is `boundary`");
    udbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&, size_type,
                 size_type, std::function<real(real)>>(),
        py::arg("fed"), py::arg("boundary"), py::arg("component"),
        py::arg("loading"),
        "builds a boundary condition imposing the values provided by the "
        "loading evolution to the given component on the boundary whose "
        "identifier is `boundary`");
    udbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&,
                 std::string_view, size_type>(),
        py::arg("fed"), py::arg("boundary"), py::arg("component"),
        "builds a boundary condition imposing zero to the given component on "
        "the boundaries whose names match the regular expression `boundary`");
    udbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&,
                 std::string_view, size_type, std::function<real(real)>>(),
        py::arg("fed"), py::arg("boundary"), py::arg("component"),
        py::arg("loading"),
        "builds a boundary condition imposing the values provided by the "
        "loading evolution to the given component on the boundaries whose "
        "names match the regular expression `boundary`");

    py::class_<mfem_mgis::UniformImposedPressureBoundaryCondition,
               mfem_mgis::AbstractBoundaryCondition, py::smart_holder>
        uipbc{m, "UniformImposedPressureBoundaryCondition"};
    uipbc.doc() =
        "class describing a uniform imposed pressure boundary condition, i.e. "
        "a boundary condition applying a uniform pressure on a set of "
        "boundaries.\n"
        "\n"
        "The imposed pressure is given by a callable taking the time as "
        "argument and returning the imposed value.";
    uipbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&, size_type,
                 std::function<real(real)>>(),
        py::arg("fed"), py::arg("boundary"), py::arg("loading"),
        "builds a boundary condition applying the pressure provided by the "
        "loading evolution on the boundary whose identifier is `boundary`");
    uipbc.def(
        py::init<const mfem_mgis::FiniteElementDiscretization&,
                 std::string_view, std::function<real(real)>>(),
        py::arg("fed"), py::arg("boundary"), py::arg("loading"),
        "builds a boundary condition applying the pressure provided by the "
        "loading evolution on the boundaries whose names match the regular "
        "expression `boundary`");

  }  // end of declareBoundaryConditions

}  // end of namespace mfem_mgis::python