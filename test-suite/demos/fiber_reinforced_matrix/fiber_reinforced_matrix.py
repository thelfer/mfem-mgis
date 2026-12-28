"""Damage evolution in a fiber reinforced matrix.

This script reproduces a test case of Manta:
https://manta-project.gitlab.io/manta/demos/frontend_examples/damage_and_fracture/micromorphic_damage/fiber_reinforced_matrix/fiber_reinforced_matrix.html
It computes the evolution of the damage in a square matrix with a circular
hole submitted to an imposed
displacement on its top boundary, with a staggered algorithm coupling a
mechanical problem and a micromorphic damage problem:

- the mechanical problem is described by the MFront behaviour
  ``MicromorphicDamageI_SpectralSplit``: it reads the damage as an external
  state variable and computes the energy release rate driving the damage
  evolution;
- the micromorphic damage problem is described by the MFront behaviour
  ``MicromorphicDamageII``: it reads the energy release rate as an external
  state variable and solves for the micromorphic damage, from which the
  damage is computed.

The two problems share the same mesh discretization. The coupling is the
staggered scheme of the original test case (``IterativeCouplingScheme`` with the
``FirstIteration`` criterion): at each time step, the mechanical problem is
solved, the energy release rate is transferred to the damage problem, the
damage problem is solved and the damage is transferred back to the mechanical
problem. The data transfers are driven from python: the external state
variables are backed by numpy buffers registered in the ``EXTERNAL_STORAGE``
mode, which are refreshed between the two resolutions with the values of the
internal state variables read with ``getInternalStateVariable``.

The mesh is the unit square with a circular hole of radius 0.2: it has been
generated with Cast3M (``mesh.dgibi``) and converted to
the Gmsh format with meshio (the mesh regeneration commands are documented
in the README of the test-suite). The material (``matrix``) and the
boundaries (``upper_boundary``, ``inner_boundary``) are tagged in the mesh:
their names are read from the ``$PhysicalNames`` section of the mesh file.

The resultant force on the top boundary is written in ``force.res`` by the
``ComputeResultantForceOnBoundary`` post-processing, as in the original test case.
The minimum, the mean and the maximum values of the damage and of the
micromorphic damage at the end of the simulation are written in
``summary.res``. The unknowns of both problems are exported in VTK format
(``mechanics-results.pvd`` and ``damage-results.pvd``). The energy curves of
the original test case integrate internal state variables
(``StoredPositiveElasticEnergy``, ``DissipatedEnergy``,
``DamageDissipatedEnergy``, ``PenalisationEnergy`` and
``MicromorphicDamageGradientEnergy``) over the domain: this post-processing
is not available from python yet.

Run with:
    mfront --obuild --interface=generic MicromorphicDamageI_SpectralSplit.mfront
    mfront --obuild --interface=generic MicromorphicDamageII.mfront
    python3 fiber_reinforced_matrix.py

This script requires numpy in addition to mfem_mgis.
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

import numpy as np

# material properties of the mechanical behaviour, as in the original test case.
# The original script also sets a RelativeResidualStiffness property: no
# behaviour reads it, so it is not set here
mechanical_properties = {"YoungModulus": 200.0,
                         "PoissonRatio": 0.2}

# material properties of the damage behaviour, as in the original test case
damage_properties = {"FractureEnergy": 1.0,
                     "CharacteristicLength": 0.02,
                     "PenalisationFactor": 150.0}

# model relative convergence criterion value, as in the original test case
reps = 1e-6

# declaration of the physical system. The mesh discretization is shared by
# the two problems: it is obtained from the physical system
ps = mfem_mgis.PhysicalSystem(MeshFileName="mesh.msh")
md = ps.getMeshDiscretization()

# ---------------------------------------------------------------------------
# mechanical problem
# ---------------------------------------------------------------------------

mechanics = mfem_mgis.NonLinearEvolutionProblem(md, {
    "FiniteElementFamily": "H1",
    "FiniteElementOrder": 1,
    "UnknownsSize": 2,
    "Hypothesis": "PlaneStrain"})

mechanics.addBehaviourIntegrator(
    "Mechanics", "matrix", "src/libBehaviour.so",
    "MicromorphicDamageI_SpectralSplit")

# material properties, set on the states at the beginning (s0) and at the end
# (s1) of the time step
mech_material = mechanics.getMaterial("matrix", 0)
for name, value in mechanical_properties.items():
    mgis.behaviour.setMaterialProperty(mech_material.s0, name, value)
    mgis.behaviour.setMaterialProperty(mech_material.s1, name, value)

# the damage read by the mechanical behaviour is registered as an external
# state variable backed by a numpy buffer in the EXTERNAL_STORAGE mode: the
# buffer is refreshed by the python loop with the damage computed by the
# damage problem. The same buffer is registered on the states at the beginning
# (s0) and at the end (s1) of the time step. The buffer is oversized: only
# the values of the external state variable are used
damage_buffer = np.zeros(mech_material.s0.n, dtype=np.float64)
mgis.behaviour.setExternalStateVariable(
    mech_material.s0, "Damage", damage_buffer,
    mgis.behaviour.MaterialStateManagerStorageMode.EXTERNAL_STORAGE)
mgis.behaviour.setExternalStateVariable(
    mech_material.s1, "Damage", damage_buffer,
    mgis.behaviour.MaterialStateManagerStorageMode.EXTERNAL_STORAGE)

# boundary conditions, as in the original test case: the hole is clamped and the
# top boundary is blocked in the x direction
mechanics.addBoundaryCondition(
    "UniformDirichlet", {"Boundary": "inner_boundary", "Component": 0})
mechanics.addBoundaryCondition(
    "UniformDirichlet", {"Boundary": "inner_boundary", "Component": 1})
mechanics.addBoundaryCondition(
    "UniformDirichlet", {"Boundary": "upper_boundary", "Component": 0})


# the imposed displacement on the top boundary is piecewise linear, as in the
# original test case
def imposed_displacement_value(t):
    return float(np.interp(t, [0.0, 1.0, 2.0], [0.0, 70e-3, 125e-3]))


mechanics.addLoadingEvolution("ImposedDisplacementValue",
                              imposed_displacement_value)
mechanics.addBoundaryCondition(
    "UniformDirichlet",
    {"Boundary": "upper_boundary", "Component": 1,
     "LoadingEvolution": "ImposedDisplacementValue"})

# solver parameters. A Newton algorithm is used by default; the convergence
# tolerance is the one used in the original test case
mechanics.setLinearSolver("UMFPackSolver", {})
mechanics.setSolverParameters({"RelativeTolerance": reps,
                               "AbsoluteTolerance": 0.0,
                               "MaximumNumberOfIterations": 50})

# post-processings: the resultant force on the top boundary and the VTK export
# of the displacement field. The energy curves of the original test case integrate
# internal state variables over the domain: this post-processing is not
# available from python yet
mechanics.addPostProcessing(
    "ComputeResultantForceOnBoundary",
    {"Boundary": "upper_boundary", "OutputFileName": "force.res"})
mechanics.addPostProcessing(
    "ParaviewExportResults", {"OutputFileName": "mechanics-results"})

# ---------------------------------------------------------------------------
# micromorphic damage problem
# ---------------------------------------------------------------------------

damage = mfem_mgis.NonLinearEvolutionProblem(md, {
    "FiniteElementFamily": "H1",
    "FiniteElementOrder": 1,
    "UnknownsSize": 1,
    "Hypothesis": "PlaneStrain"})

damage.addBehaviourIntegrator(
    "MicromorphicDamage", "matrix", "src/libBehaviour.so",
    "MicromorphicDamageII")

dmg_material = damage.getMaterial("matrix", 0)
for name, value in damage_properties.items():
    mgis.behaviour.setMaterialProperty(dmg_material.s0, name, value)
    mgis.behaviour.setMaterialProperty(dmg_material.s1, name, value)

# the energy release rate read by the damage behaviour is registered as an
# external state variable backed by a numpy buffer in the EXTERNAL_STORAGE
# mode: the buffer is refreshed by the python loop with the energy release
# rate computed by the mechanical problem. The same buffer is registered on
# the states at the beginning (s0) and at the end (s1) of the time step
energy_release_rate_buffer = np.zeros(dmg_material.s0.n, dtype=np.float64)
mgis.behaviour.setExternalStateVariable(
    dmg_material.s0, "EnergyReleaseRate", energy_release_rate_buffer,
    mgis.behaviour.MaterialStateManagerStorageMode.EXTERNAL_STORAGE)
mgis.behaviour.setExternalStateVariable(
    dmg_material.s1, "EnergyReleaseRate", energy_release_rate_buffer,
    mgis.behaviour.MaterialStateManagerStorageMode.EXTERNAL_STORAGE)

# the micromorphic damage is imposed to 0 on the hole
damage.addBoundaryCondition(
    "UniformDirichlet", {"Boundary": "inner_boundary", "Component": 0})

damage.setLinearSolver("UMFPackSolver", {})
damage.setSolverParameters({"RelativeTolerance": reps,
                            "AbsoluteTolerance": 0.0,
                            "MaximumNumberOfIterations": 500})

# post-processings: the VTK export of the micromorphic damage field. The
# energy curves of the original test case integrate internal state variables over
# the domain: this post-processing is not available from python yet
damage.addPostProcessing(
    "ParaviewExportResults", {"OutputFileName": "damage-results"})

# ---------------------------------------------------------------------------
# time discretization, as in the original test case: 5 steps up to t = 1 and 25
# steps from t = 1 to t = 2
# ---------------------------------------------------------------------------

nsteps1 = 5
nsteps2 = 25
dt1 = float(1) / nsteps1
dt2 = float(1) / nsteps2
times = ([i * dt1 for i in range(nsteps1 + 1)]
         + [1 + i * dt2 for i in range(nsteps2 + 1)][1:])

# ---------------------------------------------------------------------------
# staggered resolution: at each time step, the mechanical problem is solved,
# the energy release rate is transferred to the damage problem, the damage
# problem is solved and the damage is transferred back to the mechanical
# problem. This is the FirstIteration coupling criterion of the original test case
# ---------------------------------------------------------------------------

mechanics.executeInitialPostProcessings(0.0)
damage.executeInitialPostProcessings(0.0)

for t, dt in zip(times[:-1], np.diff(times)):
    mechanics.solve(t, dt)
    # transfer the energy release rate to the damage problem
    y = np.asarray(mfem_mgis.getInternalStateVariable(
        mech_material, "EnergyReleaseRate").getValues()).ravel()
    assert y.size <= energy_release_rate_buffer.size
    energy_release_rate_buffer[:y.size] = y

    damage.solve(t, dt)
    # transfer the damage to the mechanical problem
    d = np.asarray(mfem_mgis.getInternalStateVariable(
        dmg_material, "Damage").getValues()).ravel()
    assert d.size <= damage_buffer.size
    damage_buffer[:d.size] = d

    mechanics.executePostProcessings(t, dt)
    damage.executePostProcessings(t, dt)
    mechanics.update()
    damage.update()

# ---------------------------------------------------------------------------
# summary of the final state: the damage and the micromorphic damage
# ---------------------------------------------------------------------------

with open("summary.res", "w") as f:
    f.write("# minimum, mean and maximum values at the end of the "
            "simulation\n")
    damage_values = np.asarray(
        mfem_mgis.getInternalStateVariable(
            dmg_material, "Damage").getValues()).ravel()
    micromorphic_damage_values = np.asarray(
        damage.getUnknowns(mfem_mgis.ets)).ravel()
    for name, values in (("Damage", damage_values),
                         ("MicromorphicDamage", micromorphic_damage_values)):
        f.write(f"{name} {values.min():.14e} {values.mean():.14e} "
                f"{values.max():.14e}\n")
        print(f"{name}: [{values.min():.6e}, {values.max():.6e}]")