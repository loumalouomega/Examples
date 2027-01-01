"""Writes the meshes of the elastoplastic strip (see ../README.md)"""

LENGTH = 100.0  # [mm]
THICKNESS = 4.0 # [mm]
WIDTH = 4.0     # [mm] Only in 3D


def write_mdpa(file_name, nodes, element_name, elements, condition_name, conditions, sub_model_parts):
    """Ids are the position in the lists plus one. sub_model_parts = {name : (nodes, elements, conditions)}"""
    def block(name, rows):
        return "Begin {}\n{}End {}\n\n".format(name, "".join(row + "\n" for row in rows), name.split()[0])

    with open(file_name + ".mdpa", "w") as mdpa:
        mdpa.write("Begin Properties 1\nEnd Properties\n\n")
        mdpa.write(block("Nodes", ("{} {:.10f} {:.10f} {:.10f}".format(i + 1, *node) for i, node in enumerate(nodes))))
        for entity, name, connectivities in (("Elements", element_name, elements), ("Conditions", condition_name, conditions)):
            mdpa.write(block(entity + " " + name, ("{} 1 {}".format(i + 1, " ".join(map(str, c))) for i, c in enumerate(connectivities))))
        for name, entities in sub_model_parts.items():
            mdpa.write("Begin SubModelPart {}\n".format(name))
            for entity, ids in zip(("Nodes", "Elements", "Conditions"), entities):
                if ids:
                    mdpa.write(block("SubModelPart" + entity, map(str, ids)))
            mdpa.write("End SubModelPart\n\n")


def write_strip_2d(file_name, element_name, divisions, layers):
    """Quadrilaterals of 8 nodes, with the pressure on the upper side"""
    nx, ny = 2 * divisions + 1, 2 * layers + 1
    nodes, ids = [], {}
    for i in range(nx):
        for j in range(ny):
            if i % 2 == 0 or j % 2 == 0: # There is no node at the centre of the elements
                nodes.append((LENGTH * i / (nx - 1), THICKNESS * j / (ny - 1), 0.0))
                ids[i, j] = len(nodes)

    offsets = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    elements = [[ids[i + di, j + dj] for di, dj in offsets] for i in range(0, nx - 1, 2) for j in range(0, ny - 1, 2)]
    conditions = [[ids[i + 2, ny - 1], ids[i, ny - 1], ids[i + 1, ny - 1]] for i in range(0, nx - 1, 2)]

    write_mdpa(file_name, nodes, element_name, elements, "LineLoadCondition2D3N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "clamped": ([n for (i, _), n in ids.items() if i == 0], [], []),
        "pressure": ([n for (_, j), n in ids.items() if j == ny - 1], [], range(1, len(conditions) + 1)),
        "tip": ([ids[nx - 1, ny - 1]], [], [])})


def write_strip_3d(file_name, element_name, divisions, layers):
    """Hexahedra of 20 nodes, with one element across the width"""
    nx, ny, nz = 2 * divisions + 1, 2 * layers + 1, 3
    nodes, ids = [], {}
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                if (i % 2) + (j % 2) + (k % 2) <= 1: # Only the nodes of the edges
                    nodes.append((LENGTH * i / (nx - 1), THICKNESS * j / (ny - 1), WIDTH * k / (nz - 1)))
                    ids[i, j, k] = len(nodes)

    offsets = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2),
               (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1),
               (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2)]
    elements = [[ids[i + di, j + dj, dk] for di, dj, dk in offsets] for i in range(0, nx - 1, 2) for j in range(0, ny - 1, 2)]
    face = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    conditions = [[ids[i + di, ny - 1, dk] for di, dk in face] for i in range(0, nx - 1, 2)]

    write_mdpa(file_name, nodes, element_name, elements, "SurfaceLoadCondition3D8N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "clamped": ([n for (i, _, _), n in ids.items() if i == 0], [], []),
        "plane_strain": (range(1, len(nodes) + 1), [], []),
        "pressure": ([n for (_, j, _), n in ids.items() if j == ny - 1], [], range(1, len(conditions) + 1)),
        "tip": ([ids[nx - 1, ny - 1, k] for k in range(nz)], [], [])})


if __name__ == "__main__":
    write_strip_2d("strip_2d_total_lagrangian", "TotalLagrangianElement2D8N", 25, 2)
    write_strip_2d("strip_2d_updated_lagrangian", "UpdatedLagrangianElement2D8N", 25, 2)
    write_strip_3d("strip_3d_updated_lagrangian", "UpdatedLagrangianElement3D20N", 25, 2)
