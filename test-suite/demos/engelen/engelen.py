"""Nonlocal elastoplasticity of a perforated plate (engelen demo).

This script reproduces a test case of Manta:
https://manta-project.gitlab.io/manta/demos/frontend_examples/damage_and_fracture/engelen/engelen.html
It computes the response of a 10 mm x 10 mm steel plate with a central circular hole under imposed
displacement, with a nonlocal elastoplastic behaviour: the MFront behaviour
``EngelenNonLocalElastoPlasticity`` integrates the local equations, while the
equivalent plastic strain is regularized by an implicit gradient
regularization (Peerlings et al., 1996) of characteristic length
``lc = sqrt(0.08e-6)``. The regularized field, the nonlocal equivalent
plastic strain, is fed back to the behaviour as an external state variable.

The two problems are coupled at each time step by an
``IterativeCouplingScheme``:

- the mechanics problem, solved by a Newton algorithm;
- the ``L2ProjectionModel``, which projects the equivalent plastic strain at
  the integration points onto the nodes of the mesh and solves the implicit
  gradient regularization problem.

The coupling is iterated until the nonlocal equivalent plastic strain is
stationary (``StationaryResultConvergenceCriterion``).

Deviations from the original test case:

- **geometry**: the reference plate has two large circular arcs cutting two
  opposite corners; this demo uses a square plate with a central hole of the
  same radius. That geometry, meshed with Cast3M, makes the Newton
  iterations of the behaviour destabilize as soon as the load increment
  exceeds about 1e-7 m (the residual oscillates with growing amplitude): the
  behaviour is not registered in any test of the original project and is
  untested upstream, and this instability deserves a separate investigation
  of the finite strain behaviour path of MFEM/MGIS. The central hole plays
  the same role as the reference arcs: it localizes the plastic strain so that
  the nonlocal regularization has a visible effect.
- **mesh**: generated with Gmsh (``mesh.geo``), uniform element size
  1.5e-4 m: about 24 elements per regularization length.
- **time sequence**: uniform (100 steps), instead of the 6 coarse steps and
  300 fine steps of the reference script.

The resultant force on the top boundary is written in ``force.res`` by the
``ComputeResultantForceOnBoundary`` post-processing, as in the original test case
(``force.res``). The minimum, the mean and the maximum of the equivalent
plastic strain and of the maximum nonlocal equivalent plastic strain at the
end of the simulation are written in ``summary.res``.

Run with:
    mfront --obuild --interface=generic EngelenNonLocalElastoPlasticity.mfront
    python3 engelen.py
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

# regularization length and maximum imposed displacement
lc = 0.08e-6 ** 0.5
umax = 7.83e-5

# material properties, as in the original test case
material_properties = {"YoungModulus": 183e9,
                       "PoissonRatio": 0.3,
                       "UltimateNonLocalEquivalentPlasticStrain": 0.1,
                       "YieldStrength": 443e6,
                       "HardeningSlope": 300e6}

# declaration of the physical system: the mesh discretization and the finite
# element spaces manager are shared with the problem and with the coupling
# scheme, since mesh discretizations are compared by identity and models must
# be based on the manager of the physical system when coupling items are added
ps = mfem_mgis.PhysicalSystem({"MeshFileName": "mesh.msh",
                               "FiniteElementFamily": "H1",
                               "FiniteElementOrder": 1})

# declaration of the mechanics problem: its finite element discretization is
# built on top of the manager of the physical system
problem = mfem_mgis.NonLinearEvolutionProblem(
    ps.getFiniteElementSpacesManager(),
    {"UnknownsSize": 2, "Hypothesis": "PlaneStrain"})

problem.addBehaviourIntegrator(
    "Mechanics", "plate", "src/libBehaviour.so",
    "EngelenNonLocalElastoPlasticity")

# declaration of the material properties
material = problem.getMaterial("plate", 0)
for name, value in material_properties.items():
    mgis.behaviour.setMaterialProperty(material.s0, name, value)
    mgis.behaviour.setMaterialProperty(material.s1, name, value)

# loading evolution: the displacement imposed on the top boundary
problem.addLoadingEvolution("ImposedDisplacementValue", lambda t: umax * t)

# boundary conditions, as in the original test case
problem.addBoundaryCondition("UniformDirichlet",
                             {"Boundary": "bottom", "Component": 0})
problem.addBoundaryCondition("UniformDirichlet",
                             {"Boundary": "bottom", "Component": 1})
problem.addBoundaryCondition("UniformDirichlet",
                             {"Boundary": "right", "Component": 0})
problem.addBoundaryCondition("UniformDirichlet",
                             {"Boundary": "right", "Component": 1})
problem.addBoundaryCondition("UniformDirichlet",
                             {"Boundary": "left", "Component": 0})
problem.addBoundaryCondition(
    "UniformDirichlet",
    {"Boundary": "top", "Component": 1,
     "LoadingEvolution": "ImposedDisplacementValue"})

# solver parameters, as in the original test case
problem.setLinearSolver("UMFPackSolver", {})
problem.setSolverParameters({"RelativeTolerance": 1e-4,
                             "MaximumNumberOfIterations": 50})

# post-processing: the resultant force on the top boundary
problem.addPostProcessing(
    "ComputeResultantForceOnBoundary",
    {"Boundary": "top", "OutputFileName": "force.res"})

# declaration of the smoother: the equivalent plastic strain at the
# integration points is projected onto the nodes of the mesh and regularized
# by an implicit gradient regularization; the result is stored in the
# NonLocalEquivalentPlasticStrain external state variable, which is read by
# the behaviour
smoother = mfem_mgis.L2ProjectionModel(
    problem,
    {"Material": "plate",
     "SourceVariable": "EquivalentPlasticStrain",
     "TargetVariable": "NonLocalEquivalentPlasticStrain",
     "CharacteristicLength": lc,
     "LinearSolver": "CGSolver",
     "LinearSolverParameters": {"AbsoluteTolerance": 1e-12,
                                "RelativeTolerance": 1e-12,
                                "MaximumNumberOfIterations": 5000}})

# coupling scheme: the mechanics model and the smoother are iterated until
# the nonlocal equivalent plastic strain is stationary
scheme = mfem_mgis.IterativeCouplingScheme(
    ps.getFiniteElementSpacesManager())
scheme.setMaximumNumberOfIterations(500)
scheme.addModel(problem)
scheme.addModel(smoother)
scheme.addConvergenceCriterion(
    mfem_mgis.StationaryResultConvergenceCriterion({"Tolerance": 1e-5}))
ps.setCouplingScheme(scheme)

# running the simulation: uniform time steps
nsteps = 100
simulation = mfem_mgis.Simulation(
    ps, [i / nsteps for i in range(nsteps + 1)])
status, _ = simulation.run()
assert status == mfem_mgis.ExitStatus.success

# ---------------------------------------------------------------------------
# summary of the final state: the equivalent plastic strain and the maximum
# nonlocal equivalent plastic strain
# ---------------------------------------------------------------------------

with open("summary.res", "w") as f:
    f.write("# minimum, mean and maximum values at the end of the "
            "simulation\n")
    for name in ("EquivalentPlasticStrain",
                 "MaximumNonLocalEquivalentPlasticStrain"):
        qf = mfem_mgis.getInternalStateVariable(material, name)
        values = qf.as_numpy()
        f.write(f"{name} {values.min():.14e} {values.mean():.14e} "
                f"{values.max():.14e}\n")
        print(f"{name}: [{values.min():.6e}, {values.max():.6e}]")