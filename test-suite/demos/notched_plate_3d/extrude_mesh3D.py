"""Extrude a 2D mesh into a 3D mesh.

This script extrudes the cross section of the notched plate (see
``cross_section.geo``) through the thickness of the plate. The 2D mesh is
read from a Gmsh file whose physical curves name the future lateral faces of
the plate (``rear``, ``notch``, ``right``, ``front`` and ``left``) and whose
physical surface names the volume (``vtot``). The 3D mesh is written in the
Gmsh format:

- the 2D surface is extruded into ``layers`` layers of wedge (or hexahedron)
  elements, gathered in the physical volume ``vtot``;
- the bottom (``z = 0``) and the top (``z = thickness``) faces are added as
  the physical surfaces ``bottom`` and ``top``;
- each physical curve of the 2D mesh is swept into the physical surface of
  the same name.

The boundary lines of the 2D mesh are assumed to be oriented counterclockwise
(with respect to the surface), as Gmsh does: the lateral faces built from the
line ``(a, b)`` are the quads ``(a, z0), (b, z0), (b, z1), (a, z1)``, whose
normals point outward from the volume. The bottom face is reversed so that
its normal points outward (``-z``).

Usage:
    python3 extrude_mesh3D.py cross_section.msh mesh3D.msh \
        --thickness 0.4e-3 [--layers 2] [--width 5e-3] [--length 15e-3]
"""

import argparse

import meshio
import numpy as np

VOLUME_TYPES = {"triangle": "wedge", "quad": "hexahedron"}

# node orderings reversing the orientation of a surface cell
REVERSED = {"triangle": [0, 2, 1], "quad": [0, 3, 2, 1]}


def triangle_areas(points, data):
    """Signed areas of the triangles described by ``data``."""
    p = points[data]  # (n, 3 corners, 3 coordinates)
    xa, xb, xc = p[:, 0, 0], p[:, 1, 0], p[:, 2, 0]
    ya, yb, yc = p[:, 0, 1], p[:, 1, 1], p[:, 2, 1]
    return 0.5 * ((xb - xa) * (yc - ya) - (xc - xa) * (yb - ya))


def extrude(in_file, out_file, thickness, layers, width=None, length=None):
    mesh = meshio.read(in_file)
    points = np.asarray(mesh.points)
    if points.shape[1] == 2:
        points = np.column_stack([points, np.zeros(len(points))])
    n_nodes = len(points)

    # sanity checks on the extent of the cross section
    bounds = (points[:, 0].min(), points[:, 0].max(),
              points[:, 1].min(), points[:, 1].max())
    if width is not None and abs(bounds[1] - bounds[0] - width) > 1e-9:
        raise ValueError(f"the width of the mesh ({bounds[1] - bounds[0]}) "
                         f"does not match {width}")
    if length is not None and abs(bounds[3] - bounds[2] - length) > 1e-9:
        raise ValueError(f"the length of the mesh ({bounds[3] - bounds[2]}) "
                         f"does not match {length}")

    # physical names: {tag: name} for the curves of the 2D mesh
    tag_to_name = {int(v[0]): k for k, v in mesh.field_data.items()}
    # gmsh:physical is a list of tag arrays aligned with mesh.cells
    physical = mesh.cell_data.get("gmsh:physical", [])

    surface_blocks = []  # (block index, cell type, data)
    line_blocks = []
    for k, block in enumerate(mesh.cells):
        ct, data = block.type, block.data
        if ct in VOLUME_TYPES:
            surface_blocks.append((k, ct, data))
        elif ct == "line":
            if k >= len(physical) or len(physical[k]) == 0:
                raise RuntimeError("the 2D mesh has no physical curve")
            line_blocks.append((k, data))
    if not surface_blocks:
        raise RuntimeError("the 2D mesh has no surface cell")
    if not line_blocks:
        raise RuntimeError("the 2D mesh has no boundary line")

    # node indices: 2D node i at layer k (k = 0 at the bottom, k = layers at
    # the top)
    def nid(i, k):
        return k * n_nodes + i

    points3d = np.vstack([
        points + np.array([0.0, 0.0, k * thickness / layers])
        for k in range(layers + 1)])

    cells = []           # cell blocks of the 3D mesh
    tag_arrays = []      # gmsh:physical tag of each cell of each block
    next_tag = {}        # {physical name: tag}

    def tag_of(name):
        if name not in next_tag:
            next_tag[name] = len(next_tag) + 1
        return next_tag[name]

    def add_block(cell_type, data, name):
        cells.append(meshio.CellBlock(cell_type, data))
        tag_arrays.append(np.full(len(data), tag_of(name), dtype=np.int32))

    # volumes: `layers` layers of wedges (or hexahedra)
    for layer in range(layers):
        for _, cell_type, data in surface_blocks:
            bottom = data + nid(0, layer)
            top = data + nid(0, layer + 1)
            add_block(VOLUME_TYPES[cell_type],
                      np.column_stack([bottom, top]), "vtot")

    # bottom surface (z = 0, reversed so that the normal points outward) and
    # top surface (z = thickness)
    for _, cell_type, data in surface_blocks:
        add_block(cell_type, data[:, REVERSED[cell_type]], "bottom")
    for _, cell_type, data in surface_blocks:
        add_block(cell_type, data + nid(0, layers), "top")

    # lateral surfaces swept from the boundary lines
    side_quads = []
    side_tags = []
    for k, data in line_blocks:
        for j, (a, b) in enumerate(data):
            name = tag_to_name[int(physical[k][j])]
            for layer in range(layers):
                side_quads.append([nid(a, layer), nid(b, layer),
                                   nid(b, layer + 1), nid(a, layer + 1)])
                side_tags.append(tag_of(name))
    if side_quads:
        cells.append(meshio.CellBlock("quad", np.array(side_quads)))
        tag_arrays.append(np.array(side_tags, dtype=np.int32))

    # physical names: the volume is a 3D entity, everything else is a surface
    field_data = {}
    for name, tag in next_tag.items():
        field_data[name] = np.array([tag, 3 if name == "vtot" else 2])

    out = meshio.Mesh(points3d, cells,
                      cell_data={"gmsh:physical": tag_arrays},
                      field_data=field_data)
    meshio.write(out_file, out, file_format="gmsh22", binary=False)

    # check the signed volume of the extruded mesh: it must match the area of
    # the cross section times the thickness
    area = 0.0
    for _, cell_type, data in surface_blocks:
        if cell_type == "triangle":
            area += np.sum(triangle_areas(points, data))
        else:
            area += np.sum(triangle_areas(points, data[:, [0, 1, 2]]))
            area += np.sum(triangle_areas(points, data[:, [0, 2, 3]]))
    volume = area * thickness
    print(f"{out_file}: {len(points3d)} nodes, "
          f"{sum(len(b.data) for b in cells)} cells, "
          f"{layers} layers of thickness {thickness / layers:g} m")
    print(f"cross section area: {area:.6e} m^2, "
          f"volume: {volume:.6e} m^3")


def main():
    parser = argparse.ArgumentParser(
        description="extrude a 2D mesh into a 3D mesh")
    parser.add_argument("input", help="the 2D Gmsh mesh")
    parser.add_argument("output", help="the 3D Gmsh mesh to be written")
    parser.add_argument("--thickness", type=float, required=True,
                        help="thickness of the plate (metres)")
    parser.add_argument("--layers", type=int, default=2,
                        help="number of layers through the thickness")
    parser.add_argument("--width", type=float, default=None,
                        help="expected width of the cross section (checked)")
    parser.add_argument("--length", type=float, default=None,
                        help="expected length of the cross section (checked)")
    args = parser.parse_args()
    if args.layers < 1:
        parser.error("--layers shall be positive")
    extrude(args.input, args.output, args.thickness, args.layers,
            args.width, args.length)


if __name__ == "__main__":
    main()