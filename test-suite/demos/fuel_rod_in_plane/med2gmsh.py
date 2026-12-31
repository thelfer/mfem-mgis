"""Convert a Cast3M MED mesh to a Gmsh msh2 (ASCII) mesh with meshio.

Cast3M's ``'SORTIR' 'MED'`` writes one family per named mesh (domain or
boundary). The family membership is held by the ``FAM`` arrays of each cell
block and the family names are read by meshio into ``mesh.cell_tags``
({family_id: [name, ...]}). This script maps the families onto Gmsh physical
groups so that the ``$PhysicalNames`` section read by mfem-mgis is produced:

- in a 2D mesh, line cells become physical curves (dimension 1) and
  triangle/quad cells become the physical surface (dimension 2),
- in a 3D mesh, triangle/quad cells become physical surfaces (dimension 2)
  and tetra/hexa cells become the physical volume (dimension 3).

Usage:
    python3 med2gmsh.py input.med output.msh
"""

import sys

import meshio
import numpy as np

# cell type -> {mesh dimension: gmsh entity dimension of the cell}
ENTITY_DIM = {
    "line": {2: 1, 3: 1},
    "line3": {2: 1, 3: 1},
    "line4": {2: 1, 3: 1},
    "line6": {2: 1, 3: 1},
    "triangle": {2: 2, 3: 2},
    "triangle6": {2: 2, 3: 2},
    "triangle10": {2: 2, 3: 2},
    "quad": {2: 2, 3: 2},
    "quad8": {2: 2, 3: 2},
    "quad9": {2: 2, 3: 2},
    "tetra": {3: 3},
    "tetra10": {3: 3},
    "hexahedron": {3: 3},
    "hexahedron20": {3: 3},
    "hexahedron27": {3: 3},
    "pyramid": {3: 3},
    "pyramid14": {3: 3},
    "wedge": {3: 3},
    "wedge15": {3: 3},
    "wedge18": {3: 3},
}

VOLUME_TYPES = {"tetra", "tetra10", "hexahedron", "hexahedron20",
                "hexahedron27", "pyramid", "pyramid14", "wedge", "wedge15",
                "wedge18"}


def med_to_gmsh(in_file: str, out_file: str) -> None:
    mesh = meshio.read(in_file)
    # family id -> name (e.g. {-1: ['plate'], -2: ['bottom'], ...})
    cell_tags = mesh.cell_tags
    if not cell_tags:
        raise RuntimeError("no family found in the MED file")

    # dimension of the mesh: 3 if a volume cell block is present, 2 otherwise
    mesh_dim = 3 if any(c.type in VOLUME_TYPES for c in mesh.cells) else 2

    # physical tag assignment: tags are unique per dimension. meshio's Gmsh
    # writer expects field_data to be {name: [tag, dim]}
    next_tag = {1: 1, 2: 1, 3: 1}
    field_data = {}
    # physical tag of each cell of each block
    physical = []
    fam_tags = mesh.cell_data.get("cell_tags", [])
    for block_index, block in enumerate(mesh.cells):
        entity_dim = ENTITY_DIM[block.type][mesh_dim]
        tags = fam_tags[block_index] if block_index < len(fam_tags) else []
        block_physical = np.zeros(len(block), dtype=np.int32)
        by_name = {}
        for cell_index, family in enumerate(tags):
            names = cell_tags.get(family)
            if not names:
                continue
            for name in names:
                if name not in by_name:
                    by_name[name] = next_tag[entity_dim]
                    next_tag[entity_dim] += 1
                    field_data[name] = np.array([by_name[name], entity_dim])
                block_physical[cell_index] = by_name[name]
        physical.append(block_physical)

    mesh.field_data = field_data
    mesh.cell_data["gmsh:physical"] = physical
    meshio.write(out_file, mesh, file_format="gmsh22", binary=False)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: med2gmsh.py input.med output.msh")
    med_to_gmsh(sys.argv[1], sys.argv[2])