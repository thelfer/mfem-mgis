"""Reproduction of the castem elasticity ptest cases under the
axisymmetrical hypothesis.

This script reproduces the pressurized pipe test cases of the mtest ptest
suite (``mtest/tests/ptest/castem``): ``castemelasticity-linear``,
``castemelasticity-quadratic``, ``castemelasticity-cubic``,
``castemisotropic-elastic-linear`` and ``castemisotropic-elastic-quadratic``.
These cases share the same physics: a pipe of inner radius ``Ri = 4.2 mm``
and outer radius ``Re = 4.7 mm`` made of a linear elastic material
(``YoungModulus = 150 GPa``, ``PoissonRatio = 0.3``,
``Temperature = 293.15 K``) is loaded by a constant inner pressure
``Pi = 1.5 MPa`` and by an outer pressure ``Pe`` growing linearly from
``1.5 MPa`` to ``10 MPa``. The axial loading is ``None``: the resultant
axial force vanishes (free ends).

The ptest cases are run with the special 1D pipe model of mtest. Here the
pipe is modelled under the ``Axisymmetrical`` hypothesis: the mesh is the
meridian section ``[Ri, Re] x [0, L]`` of the pipe (``L = 10 mm``), the
unknowns are the radial and axial displacements and the behaviour is the
castem ``Elasticity`` behaviour (``Elasticity.mfront``, compiled with
``mfront --interface=generic``).

The boundary conditions are:

- ``inner`` and ``outer``: ``UniformImposedPressure`` driven by the
  ``Pi`` and ``Pe`` loading evolutions. The ptest cases are small strain
  analyses (``@PerformSmallStrainAnalysis true``), hence the pressure is
  applied along the normals of the undeformed boundary: the
  ``SmallStrainHypothesis`` parameter of the pressure boundary condition
  is set to ``True``. Without it, the pressure follows the deformation and
  the solution is off by about 3e-4 (relative), see the audit commented on
  issue #622;
- ``bottom``: ``UniformDirichlet`` with ``Component = 1``, i.e.
  ``u_z = 0``: this artificial constraint removes the axial translation;
- ``top``: ``UniformNormalDisplacement``: the normal displacement is
  uniform over the top boundary, its common value being unknown. The top
  boundary is free: the resultant axial force vanishes. The common value
  of the normal displacement is fixed by the bottom constraint: the top
  constraint alone leaves the axial translation undetermined.

The solution is checked against the Lamé solution of the pressurized pipe
under the generalized plane strain hypothesis with a vanishing resultant
axial force, which is the reference of the ptest function tests
(``InnerDisplacement`` and ``OuterDisplacement``):

    u_r(Ri) = Ri / E ((Pi (Ri^2 + Re^2) - 2 Pe Re^2) / (Re^2 - Ri^2)
                      + nu Pi)
    u_r(Re) = Re / E ((2 Pi Ri^2 - Pe (Ri^2 + Re^2)) / (Re^2 - Ri^2)
                      + nu Pe)

The stress profiles (``SRR``, ``STT`` and ``SZZ``) computed at the Gauss
points are also compared to the reference profiles shipped with mtest,
which reproduce the Lamé solution: the coordinates of the integration
points are returned by the ``getCoordinates`` function applied to the
quadrature space of the material and the profiles are sorted by the radial
coordinate. The solution is z-independent: the entries sharing a radius
are averaged and their spread is checked. These are the profile checks of
``castemelasticity-linear`` (tolerance: 1e-4 Pa) and
``castemelasticity-quadratic`` (tolerance: 1e-3 Pa), in absolute value;
``castemisotropic-elastic-quadratic`` checks the same quadratic solution
against an equivalent reference whose axial and hoop stress columns are
swapped. The cubic order has no reference profile: only the function test
of ``castemelasticity-cubic`` is reproduced. The ptest cases do not check
strain profiles.

The finite element orders 1, 2 and 3 are run, following the
``Linear``, ``Quadratic`` and ``Cubic`` element types of the ptest cases.
The absolute errors are checked against the tolerances of the ptest
function tests: 1e-10 m, the tolerance of ``castemisotropic-elastic-linear``
for the linear order, 1e-12 m, the tolerance of ``castemelasticity-cubic``
for the cubic order. The quadratic order has no ptest function test (the
quadratic ptest cases check stress profiles): it is checked against the
1e-10 m tolerance as well.

The radial displacements at the inner and outer boundaries are written in
``pipe-displacements.res``: the first column is the finite element order,
the second column is the radial displacement at the inner boundary and the
third column is the radial displacement at the outer boundary. The stress
profiles are written in ``pipe-profile-linear.res`` and
``pipe-profile-quadratic.res``: the first column is the radial position,
the second column is the radial stress, the third column is the hoop
stress and the fourth column is the axial stress.

Run with:
    mfront --obuild --interface=generic Elasticity.mfront
    python3 pressurized-pipe.py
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

import numpy as np

import mgis.behaviour

# geometry of the pipe, as in the ptest cases: the meridian section is the
# rectangle [Ri, Re] x [0, L] of mesh.geo, with L = 10 mm
RI = 4.2e-3
RE = 4.7e-3

# material properties, as in the ptest cases
YOUNG = 150e9
POISSON = 0.3
TEMPERATURE = 293.15

# pressure evolutions, as in the ptest cases
PI = 1.5e6
PE0 = 1.5e6
PE1 = 10e6

LIBRARY = "src/libBehaviour.so"
BEHAVIOUR = "Elasticity"
MESH = "mesh.msh"


def lame_displacements():
    """return the Lamé radial displacements at the inner and outer
    boundaries, at the end of the loading (Pi = 1.5 MPa, Pe = 10 MPa)"""
    u_inner = RI / YOUNG * ((PI * (RI * RI + RE * RE)
                             - 2 * PE1 * RE * RE) / (RE * RE - RI * RI)
                            + POISSON * PI)
    u_outer = RE / YOUNG * ((2 * PI * RI * RI
                             - PE1 * (RI * RI + RE * RE)) / (RE * RE
                                                             - RI * RI)
                            + POISSON * PE1)
    return u_inner, u_outer


def run_order(order):
    """run the pressurized pipe at the given finite element order and
    return the radial displacements at the inner and outer boundaries"""
    problem = mfem_mgis.NonLinearEvolutionProblem({
        "MeshFileName": MESH,
        "Hypothesis": "Axisymmetrical",
        "UnknownsSize": 2,
        "FiniteElementFamily": "H1",
        "FiniteElementOrder": order})

    problem.addBehaviourIntegrator("Mechanics", {
        "Material": "pipe",
        "Library": LIBRARY,
        "Behaviour": BEHAVIOUR})

    material = problem.getMaterial("pipe", 0)
    for s in (material.s0, material.s1):
        mgis.behaviour.setExternalStateVariable(s, "Temperature",
                                                TEMPERATURE)
        mgis.behaviour.setMaterialProperty(s, "YoungModulus", YOUNG)
        mgis.behaviour.setMaterialProperty(s, "PoissonRatio", POISSON)

    problem.addLoadingEvolution("Pi", PI)
    problem.addLoadingEvolution("Pe", {"Data": {"Times": [0.0, 1.0],
                                                "Values": [PE0, PE1]}})

    # the boundaries are referred to by the names carried by the mesh
    problem.addBoundaryCondition("UniformImposedPressure",
                                 {"Boundary": "inner",
                                  "LoadingEvolution": "Pi",
                                  "SmallStrainHypothesis": True})
    problem.addBoundaryCondition("UniformImposedPressure",
                                 {"Boundary": "outer",
                                  "LoadingEvolution": "Pe",
                                  "SmallStrainHypothesis": True})
    # u_z = 0 on the bottom boundary: the axial translation is removed
    problem.addBoundaryCondition("UniformDirichlet",
                                 {"Boundary": "bottom", "Component": 1})
    # uniform normal displacement on the top boundary: the common value is
    # determined by the loads and by the bottom constraint
    problem.addBoundaryCondition("UniformNormalDisplacement",
                                 {"Boundary": "top"})

    problem.setLinearSolver("UMFPackSolver", {})
    problem.setSolverParameters({"RelativeTolerance": 1e-10,
                                 "AbsoluteTolerance": 1e-14,
                                 "MaximumNumberOfIterations": 50})

    simulation = mfem_mgis.Simulation(problem, [0.0, 1.0])
    status, _ = simulation.run()
    if status != mfem_mgis.ExitStatus.success:
        raise RuntimeError(f"the simulation failed at order {order}")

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
    print(f"order {order}: u_r(Ri) = {u_inner:.12e} "
          f"({in_sel.sum()} nodes), u_r(Re) = {u_outer:.12e} "
          f"({out_sel.sum()} nodes)")

    # the stress profile at the Gauss points: the coordinates of the
    # integration points are returned by getCoordinates for the quadrature
    # space of the material and the solution is z-independent, so the
    # entries sharing a radius are averaged
    space = material.getPartialQuadratureSpace()
    radii = mfem_mgis.getCoordinates(space).asNumpy()[:, 0]
    stress = mfem_mgis.getThermodynamicForce(material, "Stress").asNumpy()
    profile = grouped_profile(radii, stress)
    return u_inner, u_outer, profile


def grouped_profile(radii, values):
    """group the values attached to the integration points by radius: the
    solution is z-independent, so the entries sharing a radius are averaged
    and their spread is checked. The returned list holds the tuples
    (radius, srr, stt, szz) sorted by radius: the stress components are
    ordered as (rr, zz, tt, sqrt(2) rz)"""
    npts = len(radii)
    order_idx = sorted(range(npts), key=lambda i: radii[i])
    groups = []
    group = [order_idx[0]]
    for i in order_idx[1:]:
        if radii[i] - radii[group[-1]] > 1e-9:
            groups.append(group)
            group = []
        group.append(i)
    groups.append(group)
    # the spread of the entries sharing a radius is checked against the
    # global stress scale: the components whose theoretical value is zero,
    # like the axial stress for a vanishing resultant axial force, must not
    # be judged by their own round-off level
    global_scale = np.max(np.abs(values))
    out = []
    for group in groups:
        r = sum(radii[i] for i in group) / len(group)
        cols = [np.mean([values[i, c] for i in group]) for c in (0, 2, 1)]
        for c, v in zip((0, 2, 1), cols):
            spread = max(values[i, c] for i in group) - \
                min(values[i, c] for i in group)
            if spread > 1e-8 * global_scale:
                raise RuntimeError(
                    f"the stress profile is not z-independent at r = {r}")
        out.append((r, *cols))
    return out


def parse_reference(path):
    """return the rows of a reference profile: a list of tuples of floats,
    the comment lines being skipped"""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append(tuple(float(v) for v in line.split()))
    return rows


def compare_profile(profile, ref_path, order, tolerance):
    """compare the computed stress profile with the reference profile and
    check the tolerance of the ptest profile tests: the columns are the
    radial position, the radial stress, the hoop stress and the axial
    stress"""
    ref = parse_reference(ref_path)
    if len(profile) != len(ref):
        raise RuntimeError(
            f"invalid number of profile entries at order {order}: "
            f"{len(profile)} computed, {len(ref)} expected")
    print(f"order {order}: comparison with {ref_path}")
    print(" r           dSRR        dSTT        dSZZ")
    for (r, *vals), row in zip(profile, ref):
        if abs(r - row[0]) > 1e-12:
            raise RuntimeError(
                f"the Gauss points do not match at order {order}: "
                f"r = {r}, expected {row[0]}")
        diffs = [abs(v - row[c + 1]) for c, v in enumerate(vals)]
        for c, d in enumerate(diffs):
            if d > tolerance:
                raise RuntimeError(
                    f"stress error {d:.3e} Pa exceeds the tolerance "
                    f"{tolerance:.0e} Pa at order {order}, r = {r}")
        print(f"{r:.6e} " + " ".join(f"{d:.3e}" for d in diffs))


def write_profile(path, profile):
    with open(path, "w") as f:
        f.write("# radial position, radial stress, hoop stress, axial "
                "stress (Pa)\n")
        for r, *vals in profile:
            f.write(f"{r:.15e} " + " ".join(f"{v:.15e}" for v in vals)
                    + "\n")
    print("written:", path)


def main():
    u_inner_ref, u_outer_ref = lame_displacements()
    print(f"Lamé solution: u_r(Ri) = {u_inner_ref:.12e}, "
          f"u_r(Re) = {u_outer_ref:.12e}")

    # the displacement tolerances are those of the ptest function tests
    displacement_tolerances = {1: 1e-10,  # castemisotropic-elastic-linear
                               2: 1e-10,  # quadratic order: no ptest function test
                               3: 1e-12}  # castemelasticity-cubic
    # the stress profile checks are those of castemelasticity-linear and
    # castemelasticity-quadratic. castemisotropic-elastic-quadratic checks
    # the same solution against an equivalent reference whose axial and hoop
    # stress columns are swapped
    profile_cases = {
        1: ("reference/elasticity-linear-profile.ref",
            "pipe-profile-linear.res", 1e-4),
        2: ("reference/elasticity-quadratic-profile.ref",
            "pipe-profile-quadratic.res", 1e-3)}

    lines = ["# finite element order, radial displacement at the inner "
             "boundary and at the outer boundary (m)"]
    for order in (1, 2, 3):
        u_inner, u_outer, profile = run_order(order)
        err_inner = abs(u_inner - u_inner_ref)
        err_outer = abs(u_outer - u_outer_ref)
        print(f"order {order}: absolute errors: {err_inner:.3e} m "
              f"(inner), {err_outer:.3e} m (outer); tolerance: "
              f"{displacement_tolerances[order]:.0e} m")
        if err_inner > displacement_tolerances[order]:
            raise RuntimeError(
                f"inner displacement error {err_inner:.3e} m exceeds the "
                f"tolerance {displacement_tolerances[order]:.0e} m at "
                f"order {order}")
        if err_outer > displacement_tolerances[order]:
            raise RuntimeError(
                f"outer displacement error {err_outer:.3e} m exceeds the "
                f"tolerance {displacement_tolerances[order]:.0e} m at "
                f"order {order}")
        lines.append(f"{order} {u_inner:.12e} {u_outer:.12e}")
        if order in profile_cases:
            ref_path, out_path, tolerance = profile_cases[order]
            compare_profile(profile, ref_path, order, tolerance)
            write_profile(out_path, profile)

    with open("pipe-displacements.res", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("written: pipe-displacements.res")


main()