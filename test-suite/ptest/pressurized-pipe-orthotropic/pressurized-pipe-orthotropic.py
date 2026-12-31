"""Reproduction of the castem orthotropic elastic ptest cases under the
axisymmetrical hypothesis.

This script reproduces the orthotropic pipe test cases of the mtest ptest
suite (``mtest/tests/ptest/castem``):
``castemorthotropic-elastic-linear`` and
``castemorthotropic-elastic-quadratic``. The pipe (``Ri = 4.2 mm``,
``Re = 4.7 mm``) is made of an orthotropic material
(``YoungModulus1 = 170 GPa``, ``YoungModulus2 = 100 GPa``,
``YoungModulus3 = 130 GPa``, ``PoissonRatio12 = 0.3``,
``PoissonRatio13 = 0.2``, ``PoissonRatio23 = 0.4``,
``Temperature = 293.15 K``) and is loaded by an inner pressure growing
linearly from 0 to 30 MPa and by an outer pressure growing linearly from 0
to 15 MPa. The axial loading is ``None``: the resultant axial force
vanishes (free ends).

The ptest cases are run with the special 1D pipe model of mtest, which
checks stress and strain profiles against reference profiles. The pipe is
modelled here under the ``Axisymmetrical`` hypothesis: the mesh is the
meridian section ``[Ri, Re] x [0, L]`` of the pipe (``L = 10 mm``), the
unknowns are the radial and axial displacements and the behaviour is the
castem ``OrthotropicElastic`` behaviour (``OrthotropicElastic.mfront``,
compiled with ``mfront --interface=generic``).

The mesh has 5 elements along the radius, as in the ptest cases
(``NumberOfElements 5``), and is first order: the edges of the meridian
rectangle are straight lines, so the mesh is exact, and it provides the
integration rules whose Gauss points match the Gauss points of the mtest 1D
pipe model: the order of the rule of the behaviour integrators is
``2 * OrderGrad + 1``, where ``OrderGrad`` is the order of the geometry
transformation plus the order of the finite element minus one, so the
first-order mesh provides the two-point rule of the linear runs and the
three-point rule of the quadratic runs, as in mtest. The computed profiles
can then be compared row by row with the reference profiles shipped with
mtest (``reference/*.ref``, copied from
``mtest/tests/ptest/references``). The original ptest cases are shipped
alongside this script for reference.

The ptest cases do not declare ``ShearModulus12``: this shear modulus has
no influence on the solution by symmetry of the axisymmetrical solution,
which involves no shear strain in the plane transverse to the axis of
revolution. A fake value is computed with the isotropic formula
``G12 = E1 / (2 (1 + nu12))``.

The material axes are aligned with the cylindrical directions ``(r, theta,
z)``: the mtest 1D pipe model does not apply any rotation either. The
first material axis is built as a field over the quadrature space of the
material, with the ``getPartialQuadratureSpace``, ``getCoordinates`` and
``PartialQuadratureFunction`` functions: at each integration point of the
meridian section the first material axis is the radial direction, which
reads ``(1, 0)`` in the local ``(r, z)`` frame. The second material axis is
the orthogonal of the first one and the third one is the hoop direction, so
the rotation matrix is the identity, as expected for a cylindrical
alignment. This field mechanism supports position-dependent axes, which are
not required by the ptest cases.

The ptest cases are small strain analyses
(``@PerformSmallStrainAnalysis true``): the pressure boundary conditions
carry ``SmallStrainHypothesis: True``, see the audit commented on issue
#622. The boundary conditions are the ones of the previous demos:
``UniformDirichlet`` (``u_z = 0``) on the bottom boundary and
``UniformNormalDisplacement`` on the top boundary.

The stress and strain profiles are computed at the Gauss points of the
mesh: the coordinates of the integration points are returned by the
``getCoordinates`` function applied to the quadrature space of the
material, and the profiles are sorted by the radial coordinate. The
solution is z-independent: the entries sharing a radius are averaged and
their spread is checked.

The profiles are compared with the reference profiles with the tolerances
of the ptest cases: 1e-3 Pa for the stresses (``SRR``, ``SZZ``, ``STT``)
and 1e-14 for the strains (``ERR``, ``EZZ``, ``ETT``), in absolute value.

The computed profiles are written in
``orthotropic-profile-linear.res`` and
``orthotropic-profile-quadratic.res``: the first column is the radial
position, the second column is the radial stress, the third column is the
axial stress, the fourth column is the hoop stress, the fifth column is the
radial strain, the sixth column is the axial strain and the seventh column
is the hoop strain.

Run with:
    mfront --obuild --interface=generic OrthotropicElastic.mfront
    python3 make_mesh.py
    python3 pressurized-pipe-orthotropic.py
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
YOUNG1 = 170.e9
YOUNG2 = 100.e9
YOUNG3 = 130.e9
POISSON12 = 0.3
POISSON13 = 0.2
POISSON23 = 0.4
TEMPERATURE = 293.15

# the ptest cases do not declare ShearModulus12: the shear modulus has no
# influence on the solution by symmetry of the axisymmetrical solution,
# which involves no shear strain in the plane transverse to the axis: a
# fake value is computed with the isotropic formula
SHEAR12 = YOUNG1 / (2 * (1 + POISSON12))

# pressure evolutions, as in the ptest cases
PI0 = 0.0
PI1 = 30.e6
PE0 = 0.0
PE1 = 15.e6

LIBRARY = "src/libBehaviour.so"
BEHAVIOUR = "OrthotropicElastic"

# the tolerances are those of the ptest profile tests
STRESS_TOLERANCE = 1e-3  # Pa
STRAIN_TOLERANCE = 1e-14


def run_case(order, mesh_file):
    """run the orthotropic pipe at the given finite element order and
    return the stress and strain profiles at the Gauss points: a list of
    (radius, srr, szz, stt, err, ezz, ett) sorted by radius"""
    problem = mfem_mgis.NonLinearEvolutionProblem({
        "MeshFileName": mesh_file,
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
        mgis.behaviour.setMaterialProperty(s, "YoungModulus1", YOUNG1)
        mgis.behaviour.setMaterialProperty(s, "YoungModulus2", YOUNG2)
        mgis.behaviour.setMaterialProperty(s, "YoungModulus3", YOUNG3)
        mgis.behaviour.setMaterialProperty(s, "PoissonRatio12", POISSON12)
        mgis.behaviour.setMaterialProperty(s, "PoissonRatio13", POISSON13)
        mgis.behaviour.setMaterialProperty(s, "PoissonRatio23", POISSON23)
        mgis.behaviour.setMaterialProperty(s, "ShearModulus12", SHEAR12)
    # the material axes are aligned with the cylindrical directions
    # (r, theta, z): the mtest 1D pipe model does not apply any rotation
    # either. The first material axis is given as a field built on the
    # quadrature space of the material: at each integration point of the
    # meridian section, whose coordinates are given by getCoordinates, the
    # first material axis is the radial direction, which reads (1, 0) in the
    # local (r, z) frame. The second material axis is then the orthogonal of
    # the first one and the third one is the hoop direction: the rotation
    # matrix is the identity, as expected for cylindrical alignment. The
    # field mechanism supports position-dependent axes, which are not
    # required by the ptest cases
    space = material.getPartialQuadratureSpace()
    coords = mfem_mgis.getCoordinates(space).asNumpy()
    rs_ip = coords[:, 0]
    if not (rs_ip.min() > RI and rs_ip.max() < RE):
        raise RuntimeError("the integration points do not span the wall")
    field = mfem_mgis.PartialQuadratureFunction(space, 2)
    values = field.asNumpy()
    values[:, 0] = 1.0
    values[:, 1] = 0.0
    material.setRotationMatrix(field)

    problem.addLoadingEvolution("Pi", {"Data": {"Times": [0.0, 1.0],
                                                "Values": [PI0, PI1]}})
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

    stress = mfem_mgis.getThermodynamicForce(material, "Stress").asNumpy()
    strain = mfem_mgis.getGradient(material, "Strain").asNumpy()
    if stress.shape != strain.shape:
        raise RuntimeError("invalid stress/strain shapes")

    # the radius of each integration point is the first coordinate returned
    # by getCoordinates for the quadrature space of the material: the
    # profiles are sorted by this radius
    radii = coords[:, 0]
    npts = stress.shape[0]
    if npts != len(radii):
        raise RuntimeError(
            f"invalid number of integration points ({npts}) for "
            f"{len(radii)} quadrature points")

    # the solution is z-independent: the entries sharing a radius are
    # averaged and their spread is checked
    order_idx = sorted(range(npts), key=lambda i: radii[i])
    profile = []
    group = [order_idx[0]]
    for i in order_idx[1:]:
        if radii[i] - radii[group[-1]] > 1e-9:
            profile.append(group)
            group = []
        group.append(i)
    profile.append(group)

    out = []
    for group in profile:
        r = sum(radii[i] for i in group) / len(group)
        vals = [np.mean([stress[i, c] for i in group]) for c in range(3)]
        vals += [np.mean([strain[i, c] for i in group]) for c in range(3)]
        # check the z-independence: the spread of the entries sharing a
        # radius must be at the round-off level
        for c in range(3):
            spread_s = max(stress[i, c] for i in group) - \
                min(stress[i, c] for i in group)
            spread_e = max(strain[i, c] for i in group) - \
                min(strain[i, c] for i in group)
            if spread_s > 1e-6 * max(1.0, abs(vals[c])):
                raise RuntimeError(
                    f"the stress profile is not z-independent at r = {r}")
            if spread_e > 1e-12:
                raise RuntimeError(
                    f"the strain profile is not z-independent at r = {r}")
        out.append((r, *vals))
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


def compare(profile, ref_path, order):
    """compare the computed profile with the reference profile and check
    the tolerances of the ptest profile tests"""
    ref = parse_reference(ref_path)
    if len(profile) != len(ref):
        raise RuntimeError(
            f"invalid number of profile entries at order {order}: "
            f"{len(profile)} computed, {len(ref)} expected")
    print(f"order {order}: comparison with {ref_path}")
    print(" r           dSRR        dSZZ        dSTT        "
          "dERR        dEZZ        dETT")
    for (r, *vals), row in zip(profile, ref):
        r_ref = row[0]
        if abs(r - r_ref) > 1e-12:
            raise RuntimeError(
                f"the Gauss points do not match at order {order}: "
                f"r = {r}, expected {r_ref}")
        diffs = [abs(v - row[c + 1]) for c, v in enumerate(vals)]
        # the first three columns are the stresses, the next three the
        # strains
        for c in range(3):
            if diffs[c] > STRESS_TOLERANCE:
                raise RuntimeError(
                    f"stress error {diffs[c]:.3e} Pa exceeds the tolerance "
                    f"{STRESS_TOLERANCE:.0e} Pa at order {order}, "
                    f"r = {r}")
        for c in range(3, 6):
            if diffs[c] > STRAIN_TOLERANCE:
                raise RuntimeError(
                    f"strain error {diffs[c]:.3e} exceeds the tolerance "
                    f"{STRAIN_TOLERANCE:.0e} at order {order}, r = {r}")
        print(f"{r:.6e} " + " ".join(f"{d:.3e}" for d in diffs))


def write_profile(path, profile):
    with open(path, "w") as f:
        f.write("# radial position, radial stress, axial stress, hoop "
                "stress, radial strain, axial strain, hoop strain\n")
        for r, *vals in profile:
            f.write(f"{r:.15e} " + " ".join(f"{v:.15e}" for v in vals)
                    + "\n")
    print("written:", path)


def main():
    cases = [(1, "mesh.msh",
              "reference/orthotropic-elastic-profile-linear.ref",
              "orthotropic-profile-linear.res"),
             (2, "mesh.msh",
              "reference/orthotropic-elastic-profile-quadratic.ref",
              "orthotropic-profile-quadratic.res")]
    for order, mesh_file, ref_path, out_path in cases:
        profile = run_case(order, mesh_file)
        compare(profile, ref_path, order)
        write_profile(out_path, profile)


main()