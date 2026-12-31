"""Generate mesh.msh from mesh.geo with the gmsh python module.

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