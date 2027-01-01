"""Creates the meshes of the thick-walled cylinder: an axisymmetric one and the equivalent 3D quarter of cylinder

axisymmetric.mdpa : X axis is the radial direction and Y axis is the axis of revolution (9 nodes quadrilaterals)
solid.mdpa        : Z axis is the axis of revolution (27 nodes hexahedra)
"""
import numpy as np

INNER_RADIUS = 1.0
OUTER_RADIUS = 2.0
HEIGHT = 0.25
RADIAL_DIVISIONS = 12
ANGULAR_DIVISIONS = 6

# Position of the nodes of the biquadratic quadrilateral and triquadratic hexahedron in a 3x3(x3) grid
QUADRILATERAL = [(0,0), (2,0), (2,2), (0,2), (1,0), (2,1), (1,2), (0,1), (1,1)]
HEXAHEDRON = [(0,0,0), (2,0,0), (2,2,0), (0,2,0), (0,0,2), (2,0,2), (2,2,2), (0,2,2),
              (1,0,0), (2,1,0), (1,2,0), (0,1,0), (0,0,1), (2,0,1), (2,2,1), (0,2,1), (1,0,2), (2,1,2), (1,2,2), (0,1,2),
              (1,1,0), (1,0,1), (2,1,1), (1,2,1), (0,1,1), (1,1,2), (1,1,1)]


def WriteMesh(name, nodes, element_name, elements, condition_name, conditions, sub_model_parts):
    def WriteBlock(file, block, connectivities):
        file.write(f"Begin {block}\n")
        file.writelines(f"{i + 1} 0 {' '.join(map(str, connectivity))}\n" for i, connectivity in enumerate(connectivities))
        file.write(f"End {block.split()[0]}\n\n")

    with open(name + ".mdpa", "w") as file:
        file.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        file.writelines(f"{i + 1} {x:.12g} {y:.12g} {z:.12g}\n" for i, (x, y, z) in enumerate(nodes))
        file.write("End Nodes\n\n")
        WriteBlock(file, "Elements " + element_name, elements)
        WriteBlock(file, "Conditions " + condition_name, conditions)
        for sub_model_part, (node_ids, element_ids, condition_ids) in sub_model_parts.items():
            file.write(f"Begin SubModelPart {sub_model_part}\n")
            for entity, ids in (("Nodes", node_ids), ("Elements", element_ids), ("Conditions", condition_ids)):
                file.write(f"    Begin SubModelPart{entity}\n")
                file.writelines(f"        {i}\n" for i in sorted(set(ids)))
                file.write(f"    End SubModelPart{entity}\n")
            file.write("End SubModelPart\n\n")


def CreateAxisymmetricMesh():
    radius = np.linspace(INNER_RADIUS, OUTER_RADIUS, 2 * RADIAL_DIVISIONS + 1)
    ids = np.arange(1, 3 * len(radius) + 1).reshape(len(radius), 3)
    nodes = [(r, z, 0.0) for r in radius for z in np.linspace(0.0, HEIGHT, 3)]
    elements = [[ids[2 * i + a, b] for a, b in QUADRILATERAL] for i in range(RADIAL_DIVISIONS)]
    conditions = [[ids[0, 0], ids[0, 2], ids[0, 1]]] # A positive pressure pushes the surface outwards
    WriteMesh("axisymmetric", nodes, "AxisymTotalLagrangianElement2D9N", elements, "AxisymLineLoadCondition2D3N", conditions, {
        "Parts_cylinder"  : (ids.flatten(), range(1, len(elements) + 1), []),
        "Fixed_axial"     : (ids[:, [0, 2]].flatten().tolist() + ids[:, 1].tolist(), [], []),
        "Inner_surface"   : (ids[0, :], [], [1])})


def CreateSolidMesh():
    radius = np.linspace(INNER_RADIUS, OUTER_RADIUS, 2 * RADIAL_DIVISIONS + 1)
    angle = np.linspace(0.0, 0.5 * np.pi, 2 * ANGULAR_DIVISIONS + 1)
    ids = np.arange(1, 3 * len(radius) * len(angle) + 1).reshape(len(radius), len(angle), 3)
    nodes = [(r * np.cos(t), r * np.sin(t), z) for r in radius for t in angle for z in np.linspace(0.0, HEIGHT, 3)]
    elements = [[ids[2 * i + a, 2 * j + b, c] for a, b, c in HEXAHEDRON] for i in range(RADIAL_DIVISIONS) for j in range(ANGULAR_DIVISIONS)]
    conditions = [[ids[0, 2 * j + a, b] for b, a in QUADRILATERAL] for j in range(ANGULAR_DIVISIONS)] # A positive pressure pushes the surface outwards
    WriteMesh("solid", nodes, "TotalLagrangianElement3D27N", elements, "SurfaceLoadCondition3D9N", conditions, {
        "Parts_cylinder"  : (ids.flatten(), range(1, len(elements) + 1), []),
        "Fixed_axial"     : (ids.flatten(), [], []),
        "Symmetry_x"      : (ids[:, -1, :].flatten(), [], []),
        "Symmetry_y"      : (ids[:, 0, :].flatten(), [], []),
        "Inner_surface"   : (ids[0].flatten(), [], range(1, len(conditions) + 1))})


if __name__ == "__main__":
    CreateAxisymmetricMesh()
    CreateSolidMesh()
