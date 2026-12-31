"""Reproduction of the castem tightpipe ptest cases under the
axisymmetrical hypothesis.

This script reproduces the tight pipe test cases of the mtest ptest suite
(``mtest/tests/ptest/castem``): ``castemtightpipe-linear``,
``castemtightpipe-quadratic``, ``castemtightpipe-gd-linear`` and
``castemtightpipe-gd-quadratic``. The pipe (``Ri = 4.2 mm``, ``Re = 4.7 mm``,
linear elastic material: ``YoungModulus = 150 GPa``, ``PoissonRatio = 0.3``)
is closed and filled with an ideal gas at the filling pressure
``P0 = 1e5 Pa`` and the filling temperature ``T0 = 293.15 K``. The temperature
grows linearly up to 693.15 K: at constant volume, the ideal gas law reduces
the inner pressure to ``Pi(t) = P0 T(t) / T0``, a plain loading evolution
(there is no outer pressure). The axial loading is the default one of the
mtest pipe model, the end cap effect: the axial stress is uniform,
``sigma_zz = Pi(t) Ri^2 / (Re^2 - Ri^2)``.

The pipe is modelled under the ``Axisymmetrical`` hypothesis: the mesh is the
meridian section ``[Ri, Re] x [0, L]`` of the pipe (``L = 10 mm``), the
unknowns are the radial and axial displacements. Two behaviours are run:

- the small strain runs (``castemtightpipe-linear`` and
  ``castemtightpipe-quadratic``): the castem ``Elasticity`` behaviour
  (``Elasticity.mfront``), with ``SmallStrainHypothesis`` set to ``True`` so
  that the pressure is applied along the normals of the undeformed boundary
  (see the audit commented on issue #622);
- the finite strain runs (``castemtightpipe-gd-linear`` and
  ``castemtightpipe-gd-quadratic``): the castem
  ``LogarithmicStrainElasticity`` behaviour (``LogarithmicStrainElasticity.mfront``),
  the multidimensional counterpart of the ``LogarithmicStrain1D`` wrapper of
  the ptest cases: the same Hencky strain measure. The pressure follows the
  deformation (default of the pressure boundary condition) and the volume
  correction of the pressure, which is of the order of the strains, is
  absorbed by the tolerance of the ptest cases.

The finite element orders 1 and 2 are run, following the ``Linear`` and
``Quadratic`` element types of the ptest cases.

The boundary conditions are:

- ``inner``: ``UniformImposedPressure`` driven by the ``Pi`` loading
  evolution;
- ``bottom``: ``UniformDirichlet`` with ``Component = 1``, i.e.
  ``u_z = 0``: this artificial constraint removes the axial translation;
- ``top``: ``UniformNormalDisplacement`` and ``UniformImposedPressure``
  driven by the ``Q`` loading evolution: the end cap effect is represented by
  a uniform pressure ``Q = -sigma_zz`` over the top boundary, whose resultant
  reproduces the force exercised by the gas pressure over the end cap. The
  pressure is negative: the wall is in axial tension. The pressure over the
  bottom boundary is not required: the bottom degrees of freedom are
  constrained, so a pressure applied there only changes the reaction.

The ptest cases do not evolve the temperature seen by the material: the
castem behaviours do not depend on it. The temperature effect is carried by
the ``Pi`` loading evolution.

The solution is checked against the Lamé solution of the pressurized pipe
under the end cap effect, which is the reference of the ptest function
tests (``InnerDisplacement`` and ``OuterDisplacement``, tolerance 5e-10 m):

    u_r(Ri) = Ri / E ((Pi (Ri^2 + Re^2) - 2 Pe Re^2) / (Re^2 - Ri^2)
                      + nu Pi - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))
    u_r(Re) = Re / E ((2 Pi Ri^2 - Pe (Ri^2 + Re^2)) / (Re^2 - Ri^2)
                      + nu Pe - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))

evaluated at the end of the heating (``Pi = P0 * 693.15 / 293.15``,
``Pe = 0``).

The results are written in ``pipe-displacements.res``: the first column is
the finite strain flag (zero for the small strain runs, one for the finite
strain runs), the second column is the finite element order, the third column
is the radial displacement at the inner boundary and the fourth column is the
radial displacement at the outer boundary.

Run with:
    mfront --obuild --interface=generic Elasticity.mfront
    mfront --obuild --interface=generic LogarithmicStrainElasticity.mfront
    python3 pressurized-pipe-tightpipe.py
"""

try:
    import mfem_mgis
except ImportError:
    # when the test-suite is run from the installation directory, the python
    # modules live in <prefix>/lib/pythonX.Y/site-packages, where <prefix> is
    # the installation prefix of the library, i.e. five directories above this
    # script
    import glob
    import os
    import sys

    prefix = os.path.abspath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     *([os.pardir] * 5)))
    sys.path.extend(
        glob.glob(os.path.join(prefix, "lib", "python*", "site-packages")))
    import mfem_mgis

import mgis.behaviour

# geometry of the pipe, as in the ptest cases: the meridian section is the
# rectangle [Ri, Re] x [0, L] of mesh.geo, with L = 10 mm
RI = 4.2e-3
RE = 4.7e-3

# material properties, as in the ptest cases
YOUNG = 150e9
POISSON = 0.3
TEMPERATURE = 293.15

# gas filling state, as in the ptest cases
P0 = 1.e5
T0 = 293.15
T1 = 693.15

MESH = "mesh.msh"

# inner pressure at the end of the heating: Pi = P0 T1 / T0 (constant
# volume, ideal gas law)
PI1 = P0 * T1 / T0


def axial_stress(pi):
    """uniform axial stress exercised by the end cap (Pe = 0)"""
    return pi * RI * RI / (RE * RE - RI * RI)


def lame_displacements():
    """return the Lamé radial displacements at the inner and outer
    boundaries, at the end of the heating, under the end cap effect"""
    u_inner = RI / YOUNG * ((PI1 * (RI * RI + RE * RE)) / (RE * RE - RI * RI)
                            + POISSON * PI1
                            - POISSON * axial_stress(PI1))
    u_outer = RE / YOUNG * ((2 * PI1 * RI * RI) / (RE * RE - RI * RI)
                            - POISSON * axial_stress(PI1))
    return u_inner, u_outer


def run_case(finite_strain, order):
    """run the tight pipe at the given finite element order and return the
    radial displacements at the inner and outer boundaries"""
    if finite_strain:
        # both behaviours are compiled into the same library by
        # mfront --obuild (see the .check file)
        library = "src/libBehaviour.so"
        behaviour = "LogarithmicStrainElasticity"
        # the residual noise floor of the finite strain runs sits at about
        # 2e-10 relative: a 1e-10 relative tolerance is never satisfied
        relative_tolerance = 1e-8
    else:
        library = "src/libBehaviour.so"
        behaviour = "Elasticity"
        relative_tolerance = 1e-10

    problem = mfem_mgis.NonLinearEvolutionProblem({
        "MeshFileName": MESH,
        "Hypothesis": "Axisymmetrical",
        "UnknownsSize": 2,
        "FiniteElementFamily": "H1",
        "FiniteElementOrder": order})

    problem.addBehaviourIntegrator("Mechanics", {
        "Material": "pipe",
        "Library": library,
        "Behaviour": behaviour})

    material = problem.getMaterial("pipe", 0)
    for s in (material.s0, material.s1):
        mgis.behaviour.setExternalStateVariable(s, "Temperature",
                                                TEMPERATURE)
        mgis.behaviour.setMaterialProperty(s, "YoungModulus", YOUNG)
        mgis.behaviour.setMaterialProperty(s, "PoissonRatio", POISSON)

    # Pi(t) = P0 T(t) / T0 with T linear in time: the two-point Data
    # evolution is exact. Pe = 0: no boundary condition is added on the
    # outer boundary, which is free
    problem.addLoadingEvolution("Pi", {"Data": {"Times": [0.0, 1.0],
                                                "Values": [P0, PI1]}})
    # end cap pressure: Q = -sigma_zz = -Pi(t) Ri^2 / (Re^2 - Ri^2), linear
    # in time
    problem.addLoadingEvolution("Q", {"Data": {"Times": [0.0, 1.0],
                                               "Values": [-axial_stress(P0),
                                                          -axial_stress(PI1)]}})

    # the boundaries are referred to by the names carried by the mesh
    pressure_params = {"Boundary": "inner", "LoadingEvolution": "Pi"}
    if not finite_strain:
        # the ptest cases are small strain analyses: the pressure is applied
        # along the normals of the undeformed boundary
        pressure_params["SmallStrainHypothesis"] = True
    problem.addBoundaryCondition("UniformImposedPressure", pressure_params)
    # u_z = 0 on the bottom boundary: the axial translation is removed
    problem.addBoundaryCondition("UniformDirichlet",
                                 {"Boundary": "bottom", "Component": 1})
    # uniform normal displacement on the top boundary: the common value is
    # determined by the loads and by the bottom constraint
    problem.addBoundaryCondition("UniformNormalDisplacement",
                                 {"Boundary": "top"})
    # end cap effect: uniform pressure over the top boundary
    top_params = {"Boundary": "top", "LoadingEvolution": "Q"}
    if not finite_strain:
        top_params["SmallStrainHypothesis"] = True
    problem.addBoundaryCondition("UniformImposedPressure", top_params)

    problem.setLinearSolver("UMFPackSolver", {})
    problem.setSolverParameters({"RelativeTolerance": relative_tolerance,
                                 "AbsoluteTolerance": 1e-14,
                                 "MaximumNumberOfIterations": 50})

    simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
    status, _ = simulation.run()
    if status != mfem_mgis.ExitStatus.success:
        raise RuntimeError(
            f"the simulation failed (finite strain: {finite_strain}, "
            f"order: {order})")

    coords = problem.getUnknownsCoordinates().asNumpy()
    unknowns = problem.getUnknowns(mfem_mgis.ets).asNumpy()
    rs = coords[:, 0]
    ur = unknowns[:, 0]

    # the radial displacement is z-independent: the nodes of the inner and
    # outer boundaries all share the same value
    tol = 0.01 * (RE - RI)
    in_sel = rs < RI + tol
    out_sel = rs > RE - tol
    u_inner = ur[in_sel].mean()
    u_outer = ur[out_sel].mean()
    print(f"finite strain: {finite_strain}, order {order}: "
          f"u_r(Ri) = {u_inner:.12e} ({in_sel.sum()} nodes), "
          f"u_r(Re) = {u_outer:.12e} ({out_sel.sum()} nodes)")
    return u_inner, u_outer


def main():
    u_inner_ref, u_outer_ref = lame_displacements()
    print(f"Lamé solution: u_r(Ri) = {u_inner_ref:.12e}, "
          f"u_r(Re) = {u_outer_ref:.12e}")

    # the tolerance is that of the ptest function tests
    tolerance = 5e-10  # castemtightpipe-linear

    lines = ["# finite strain flag, finite element order, radial "
             "displacement at the inner boundary and at the outer boundary "
             "(m)"]
    for finite_strain in (False, True):
        for order in (1, 2):
            u_inner, u_outer = run_case(finite_strain, order)
            err_inner = abs(u_inner - u_inner_ref)
            err_outer = abs(u_outer - u_outer_ref)
            print(f"finite strain: {finite_strain}, order {order}: absolute "
                  f"errors: {err_inner:.3e} m (inner), {err_outer:.3e} m "
                  f"(outer); tolerance: {tolerance:.0e} m")
            if err_inner > tolerance:
                raise RuntimeError(
                    f"inner displacement error {err_inner:.3e} m exceeds "
                    f"the tolerance {tolerance:.0e} m (finite strain: "
                    f"{finite_strain}, order: {order})")
            if err_outer > tolerance:
                raise RuntimeError(
                    f"outer displacement error {err_outer:.3e} m exceeds "
                    f"the tolerance {tolerance:.0e} m (finite strain: "
                    f"{finite_strain}, order: {order})")
            flag = int(finite_strain)
            lines.append(f"{flag} {order} {u_inner:.12e} {u_outer:.12e}")

    with open("pipe-displacements.res", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("written: pipe-displacements.res")


main()