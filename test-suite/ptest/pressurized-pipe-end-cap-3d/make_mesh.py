"""Generate the 22.5 degree hollow cylinder wedge (pipe sector) mesh.

The wedge spans theta in [0, ALPHA] with ALPHA = 22.5 degrees. Its two flat
faces are symmetry planes; because ALPHA is not a multiple of 90 degrees
they are not aligned with the cartesian axes, so their symmetry condition
is a zero normal displacement (ImposedNormalDisplacement) rather than a
single-component UniformDirichlet.

The exact sector face is built as the intersection of an annulus (exact
circles) with a large triangle spanning the sector (straight radial edges),
then extruded along z. The physical groups are named so that the analysis
can refer to them by name: inner, outer, bottom, top, symmetry_a
(theta = 0), symmetry_b (theta = ALPHA), and the volume is named pipe.
Surfaces are classified by the centroid of their mesh triangles.

The mesh is written in the MSH 2.2 format: the MSH 4.1 format crashes the
MFEM reader (see the audit commented on issue #622).

Run with:
    python3 make_mesh.py
"""
import math

import gmsh
import numpy as np

RI, RE, L = 4.2e-3, 4.7e-3, 10e-3
ALPHA = math.radians(22.5)
RFAR = 10.0 * RE  # triangle circumradius, >> Re

gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 2)
gmsh.model.add("pipe")
oc = gmsh.model.occ


def tag_of(res):
    """extract the integer tag from an OCC primitive result"""
    if isinstance(res, tuple):
        res = res[0]
    if isinstance(res, (list, tuple)):
        res = res[0]
    if isinstance(res, tuple):
        res = res[1]
    return int(res)


# exact annulus
d1 = tag_of(oc.addDisk(0, 0, 0, RE, RE))
d2 = tag_of(oc.addDisk(0, 0, 0, RI, RI))
ann2d = tag_of(oc.cut([(2, d1)], [(2, d2)]))

# large triangle spanning the sector: O=(0,0), A=(RFAR,0),
# B=RFAR*(cos,sin)(ALPHA)
o = tag_of(oc.addPoint(0, 0, 0))
a = tag_of(oc.addPoint(RFAR, 0, 0))
b = tag_of(oc.addPoint(RFAR * math.cos(ALPHA), RFAR * math.sin(ALPHA), 0))
l1 = tag_of(oc.addLine(o, a))
l2 = tag_of(oc.addLine(a, b))
l3 = tag_of(oc.addLine(b, o))
tri_loop = tag_of(oc.addCurveLoop([l1, l2, l3]))
tri = tag_of(oc.addPlaneSurface([tri_loop]))

# sector = annulus intersect triangle, then extrude along z
sector = tag_of(oc.intersect([(2, ann2d)], [(2, tri)]))
res = oc.extrude([(2, sector)], 0, 0, L)
vols = [t for d, t in res if d == 3]
assert len(vols) == 1, res
oc.synchronize()

gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 72)
gmsh.option.setNumber("Mesh.MeshSizeMin", 2.0e-4)
gmsh.option.setNumber("Mesh.MeshSizeMax", 8.0e-4)
gmsh.model.mesh.generate(3)

# sanity check on the nodes: no node close to the axis, radii in [Ri, Re]
node_tags, coord, _ = gmsh.model.mesh.getNodes()
coord = np.asarray(coord).ravel()
rs = np.hypot(coord[0::3], coord[1::3])
print("min/max radius:", rs.min(), rs.max())
assert rs.min() > RI * 0.999 and rs.max() < RE * 1.001

# classify the geometric surfaces
cos_a, sin_a = math.cos(ALPHA), math.sin(ALPHA)
tol_z, tol_plane, tol_r = 0.1 * L, 1e-9, 0.3 * (RE - RI)
groups = {1: [], 2: [], 3: [], 4: [], 5: [], 6: []}
for dim, stag in gmsh.model.getEntities(2):
    _, etags, enodes = gmsh.model.mesh.getElements(2, stag)
    enodes = np.asarray(enodes).ravel()
    node_index = {int(t): i for i, t in enumerate(np.asarray(node_tags))}
    cs = []
    for i in range(len(enodes) // 3):
        tri_nodes = enodes[3 * i:3 * i + 3]
        idx = np.array([node_index[int(n)] for n in tri_nodes])
        cs.append([coord[3 * idx].mean(), coord[3 * idx + 1].mean(),
                   coord[3 * idx + 2].mean()])
    cs = np.asarray(cs).mean(axis=0)
    xc, yc, zc = cs
    if zc < tol_z:
        groups[3].append(stag)
    elif zc > L - tol_z:
        groups[4].append(stag)
    elif abs(yc) < tol_plane:
        groups[5].append(stag)                       # theta = 0 plane
    elif abs(yc * cos_a - xc * sin_a) < tol_plane:
        groups[6].append(stag)                       # theta = ALPHA plane
    elif abs(math.hypot(xc, yc) - RI) < tol_r:
        groups[1].append(stag)
    elif abs(math.hypot(xc, yc) - RE) < tol_r:
        groups[2].append(stag)
    else:
        raise RuntimeError(f"unclassified surface {stag} at {cs}")

print({k: len(v) for k, v in groups.items()})
assert all(len(v) == 1 for v in groups.values()), groups

boundary_names = {1: "inner", 2: "outer", 3: "bottom", 4: "top",
                  5: "symmetry_a", 6: "symmetry_b"}
for g, tags in groups.items():
    gmsh.model.addPhysicalGroup(2, tags, g)
    gmsh.model.setPhysicalName(2, g, boundary_names[g])
gmsh.model.addPhysicalGroup(3, vols, 10)
gmsh.model.setPhysicalName(3, 10, "pipe")

gmsh.option.setNumber("Mesh.SaveAll", 0)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("mesh.msh")
gmsh.finalize()
print("written: mesh.msh")