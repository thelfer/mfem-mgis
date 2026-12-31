/*!
 * \file   PeriodicNonLinearEvolutionProblem.cxx
 * \brief  this file declares the python bindings of the
 * `PeriodicNonLinearEvolutionProblem` class
 *
 * The constructors of the class take a finite element discretization, which
 * is not exposed to python: the problem is built from a dictionary of
 * parameters, from which the finite element discretization is created, as it
 * is done for the `NonLinearEvolutionProblem` class. The periodic boundary
 * conditions are set from the two opposite corners of the computation domain
 * or from the type of the boundary condition to be set. The hypothesis is
 * fixed to `Tridimensional`. The evolution of the macroscopic gradients is
 * set from the parameters of loading evolutions: the overload taking a
 * function is not exposed.
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <vector>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {


  /*!
   * \brief builds the finite element discretization and the periodic
   * problem from the two opposite corners of the computation domain
   * \param[in, out] ctx: execution context
   * \param[in] may_throw: dummy attribute to indicate that this function
   * may throw
   * \param[in] p: parameters used to initialize the finite element
   * discretization
   * \param[in] corner1: one corner of the computation domain
   * \param[in] corner2: second corner of the computation domain
   * \return the problem
   */
  static std::shared_ptr<PeriodicNonLinearEvolutionProblem>
  makePeriodicProblem(
      attributes::MayThrow,
      mgis::Context& ctx,
      const Parameters& p,
      const std::vector<real>& corner1,
      const std::vector<real>& corner2) {
    auto fed = FiniteElementDiscretization(ctx, p);
    if (corner1.empty() || (corner1.size() != corner2.size())) {
      raise(
          "PeriodicNonLinearEvolutionProblem: corner1 and corner2 shall "
          "have the same number of components");
    }
    const auto dim = getSpaceDimension(fed);
    if (corner1.size() != dim) {
      raise(
          "PeriodicNonLinearEvolutionProblem: the corners shall have as "
          "many components as the space dimension of the mesh (" +
          std::to_string(dim) + ")");
    }
    return std::make_shared<PeriodicNonLinearEvolutionProblem>(
        ctx, fed, corner1, corner2);
  }  // end of makePeriodicProblem

  /*!
   * \brief same as the overload above, the periodic boundary conditions
   * being set from the type of the boundary condition
   * \param[in] may_throw: dummy attribute to indicate that this function
   * may throw
   * \param[in, out] ctx: execution context
   * \param[in] p: parameters used to initialize the finite element
   * discretization
   * \param[in] bct: type of the boundary condition to be set
   * \return the problem
   */
  static std::shared_ptr<PeriodicNonLinearEvolutionProblem>
  makePeriodicProblem(attributes::MayThrow, mgis::Context& ctx,
                      const Parameters& p, BoundaryConditionType bct) {
    auto fed = FiniteElementDiscretization(ctx, p);
    return std::make_shared<PeriodicNonLinearEvolutionProblem>(ctx, fed, bct);
  }  // end of makePeriodicProblem

  void declarePeriodicNonLinearEvolutionProblem(py::module_& m) {
    // the type of the boundary condition set on the problem when the corners
    // of the computation domain are not provided: the zero value is imposed
    // on the displacement field at xmin, ymin or zmin. No docstring is set
    // on the enumeration: pybind11 installs a read-only property for it
    py::enum_<BoundaryConditionType> boundary_condition_type{
        m, "BoundaryConditionType"};
    boundary_condition_type.value("FIX_XMIN", BoundaryConditionType::FIX_XMIN)
        .value("FIX_YMIN", BoundaryConditionType::FIX_YMIN)
        .value("FIX_ZMIN", BoundaryConditionType::FIX_ZMIN);

    // the shared pointer holder matches the one of the base class: pybind11
    // requires all the classes of a hierarchy to share the same holder kind
    py::class_<PeriodicNonLinearEvolutionProblem, NonLinearEvolutionProblem,
               std::shared_ptr<PeriodicNonLinearEvolutionProblem>>
        cls{m, "PeriodicNonLinearEvolutionProblem"};
    cls.doc() =
        "class for solving non linear evolution problems submitted to "
        "periodic boundary conditions.\n"
        "\n"
        "The problem is a `NonLinearEvolutionProblem`: all its methods are "
        "available. The mesh itself shall be periodic, i.e. the vertices of "
        "the opposite faces shall be identified in the mesh file: the problem "
        "only blocks the rigid body translations, at the creation of the "
        "problem, from the two opposite corners of the computation domain or "
        "from the type of the boundary condition to be set. If the mesh is "
        "not periodic, for instance if it is generated by `CartesianMesh`, "
        "the outer faces are free: the displacement cancels the macroscopic "
        "gradients and the stresses vanish, without any error. "
        "The problem is initialized from a dictionary of parameters "
        "describing the finite element discretization (see "
        "`NonLinearEvolutionProblem`); the hypothesis is fixed to "
        "`Tridimensional` and the `Hypothesis` parameter is not accepted.\n"
        "\n"
        "The evolution of the macroscopic gradients is set with "
        "`setMacroscopicGradientsEvolution`.";

    // constructor without context: the periodic boundary conditions are set
    // from the two opposite corners of the computation domain
    cls.def(py::init([](const Parameters& p, const std::vector<real>& corner1,
                        const std::vector<real>& corner2) {
              mgis::Context ctx;
              return makePeriodicProblem(may_throw, ctx, p, corner1, corner2);
            }),
            py::arg("params"), py::arg("corner1"), py::arg("corner2"),
            "initializes the problem from a dictionary of parameters and "
            "from the two opposite corners of the computation domain");

    // constructor with context: the context is passed explicitly and the
    // periodic boundary conditions are set from the two opposite corners of
    // the computation domain
    cls.def(py::init([](mgis::Context& ctx, const Parameters& p,
                        const std::vector<real>& corner1,
                        const std::vector<real>& corner2) {
              return makePeriodicProblem(may_throw, ctx, p, corner1, corner2);
            }),
            py::arg("ctx"), py::arg("params"), py::arg("corner1"),
            py::arg("corner2"),
            "initializes the problem from a dictionary of parameters, the two "
            "opposite corners of the computation domain and an explicit "
            "context");

    // constructor without context: the boundary condition is set from the
    // type of the boundary condition. The zero value is imposed on the
    // displacement field at xmin, ymin or zmin
    cls.def(py::init([](const Parameters& p, BoundaryConditionType bct) {
              mgis::Context ctx;
              return makePeriodicProblem(may_throw, ctx, p, bct);
            }),
            py::arg("params"), py::arg("bct") = BoundaryConditionType::FIX_XMIN,
            "initializes the problem from a dictionary of parameters and from "
            "the type of the boundary condition to be set");

    // constructor with context: the context is passed explicitly and the
    // boundary condition is set from the type of the boundary condition
    cls.def(py::init([](mgis::Context& ctx, const Parameters& p,
                        BoundaryConditionType bct) {
              return makePeriodicProblem(may_throw, ctx, p, bct);
            }),
            py::arg("ctx"), py::arg("params"),
            py::arg("bct") = BoundaryConditionType::FIX_XMIN,
            "initializes the problem from a dictionary of parameters, the "
            "type of the boundary condition to be set and an explicit "
            "context");

    // sets the evolution of the macroscopic gradients: each component of the
    // macroscopic gradients is described by the parameters of a loading
    // evolution, as declared in the `LoadingEvolutionFactory`. The overload
    // taking a function is not exposed
    def(cls, "setMacroscopicGradientsEvolution",
        static_cast<bool (PeriodicNonLinearEvolutionProblem::*)(
            mgis::Context&, const std::vector<Parameter>&)>(
            &PeriodicNonLinearEvolutionProblem::
                setMacroscopicGradientsEvolution),
        py::arg("evolutions"),
        "sets the evolution of the macroscopic gradients.\n"
        "\n"
        "The evolution is described by a list with one entry per component "
        "of the macroscopic gradients: each entry is parsed as a loading "
        "evolution. It is either a raw number, which is converted to a "
        "constant loading evolution, or a dictionary with a unique entry, "
        "associating "
        "the type of the loading evolution, as declared in the "
        "`LoadingEvolutionFactory` (`Data` or `Formula`), to its parameters, "
        "for instance [{'Formula': 't'}, 0.0, 0.0]. For the `Formula` "
        "type, a plain string is accepted as a shorthand: {'Formula': 't'} "
        "is equivalent to {'Formula': {'Formula': 't'}}. A constant "
        "evolution can also be written {'Constant': 0.0}. The evolutions are "
        "evaluated by the solver with the time at the beginning of the time "
        "step plus the time increment.");

    // returns the value of the macroscopic gradients at the end of the time
    // step: the result is monadic, so an exception is raised if the evolution
    // has not been set or if a loading evolution cannot be evaluated
    def(cls, "getMacroscopicGradients",
        &PeriodicNonLinearEvolutionProblem::getMacroscopicGradients,
        py::arg("t"), py::arg("dt"),
        "returns the value of the macroscopic gradients at the end of the "
        "time step.\n"
        "\n"
        "The time step spans from `t` to `t + dt`. An exception is raised "
        "if the evolution of the macroscopic gradients has not been set or "
        "if one of the loading evolutions cannot be evaluated.");

  }  // end of declarePeriodicNonLinearEvolutionProblem

}  // end of namespace mfem_mgis::python