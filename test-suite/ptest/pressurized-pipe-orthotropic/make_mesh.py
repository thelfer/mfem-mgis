"""Generate mesh.msh from mesh.geo with the gmsh python module.

The mesh is first order: the geometry of the meridian section is a
rectangle, whose edges are straight lines, so the first-order mesh is
exact. It is also the mesh whose Gauss points match the Gauss points of
the mtest 1D pipe model for the finite element orders 1 and 2: the order
of the integration rule of the behaviour integrators is 2 * OrderGrad + 1,
where OrderGrad is the order of the geometry transformation plus the order
of the finite element minus one, so a first-order mesh provides the
two-point rule of the linear runs and the three-point rule of the
quadratic runs, as in mtest.

The mesh is written in the MSH 2.2 format: the MSH 4.1 format crashes the
MFEM reader (see the audit commented on issue #622).

Run with:
    python3 make_mesh.py
"""
import gmsh

gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.open("mesh.geo")
gmsh.model.mesh.generate(2)
gmsh.write("mesh.msh")
gmsh.finalize()
print("written: mesh.msh")