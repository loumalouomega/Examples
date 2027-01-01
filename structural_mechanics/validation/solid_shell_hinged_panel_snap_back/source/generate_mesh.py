"""Writes the meshes of a quarter of the hinged cylindrical panel (see ../README.md)

The quarter is 0 <= theta <= 0.1 rad and 0 <= y <= 254 mm, with the load at the corner theta = 0, y = 0.
"""
import math

RADIUS = 2540.0     # Middle surface [mm]
ANGLE = 0.1         # Half of the subtended angle [rad]
HALF_LENGTH = 254.0 # [mm]
THICKNESS = 6.35    # [mm]


def write_mesh(file_name, element_name, divisions, layers):
    """layers = 0 writes a shell in the middle surface"""
    n = divisions + 1
    levels = layers + 1
    node_id = lambda i, j, k: k * n * n + j * n + i + 1

    nodes = []
    for k in range(levels):
        radius = RADIUS + (THICKNESS * (k / layers - 0.5) if layers > 0 else 0.0)
        for j in range(n):
            for i in range(n):
                angle = ANGLE * i / divisions
                nodes.append((radius * math.sin(angle), HALF_LENGTH * j / divisions, radius * math.cos(angle) - RADIUS))

    elements = []
    for k in range(max(layers, 1)):
        for j in range(divisions):
            for i in range(divisions):
                face = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                if layers == 0:
                    elements.append([node_id(*p, 0) for p in face])
                elif element_name.endswith("3D8N"):
                    elements.append([node_id(*p, k) for p in face] + [node_id(*p, k + 1) for p in face])
                else: # Two prisms
                    for triangle in ([face[0], face[1], face[2]], [face[0], face[2], face[3]]):
                        elements.append([node_id(*p, k) for p in triangle] + [node_id(*p, k + 1) for p in triangle])

    # The hinge is in the middle surface, so the solid-shell meshes need an even number of layers
    middle = layers // 2
    sub_model_parts = {
        "symmetry_x": [node_id(0, j, k) for k in range(levels) for j in range(n)],
        "symmetry_y": [node_id(i, 0, k) for k in range(levels) for i in range(n)],
        "hinge": [node_id(divisions, j, middle) for j in range(n)],
        "load": [node_id(0, 0, k) for k in range(levels)],
        "point_A": [node_id(0, 0, middle)],
        "point_B": [node_id(0, divisions, middle)]}

    with open(file_name + ".mdpa", "w") as mdpa:
        mdpa.write("Begin Properties 1\nEnd Properties\n\nBegin Nodes\n")
        for i, node in enumerate(nodes):
            mdpa.write("{} {:.10f} {:.10f} {:.10f}\n".format(i + 1, *node))
        mdpa.write("End Nodes\n\nBegin Elements {}\n".format(element_name))
        for i, element in enumerate(elements):
            mdpa.write("{} 1 {}\n".format(i + 1, " ".join(map(str, element))))
        mdpa.write("End Elements\n\nBegin Conditions PointLoadCondition3D1N\n")
        for i, node in enumerate(sub_model_parts["load"]):
            mdpa.write("{} 1 {}\n".format(i + 1, node))
        mdpa.write("End Conditions\n\nBegin SubModelPart structure\n  Begin SubModelPartNodes\n")
        mdpa.writelines("    {}\n".format(i + 1) for i in range(len(nodes)))
        mdpa.write("  End SubModelPartNodes\n  Begin SubModelPartElements\n")
        mdpa.writelines("    {}\n".format(i + 1) for i in range(len(elements)))
        mdpa.write("  End SubModelPartElements\nEnd SubModelPart\n")
        for name, ids in sub_model_parts.items():
            mdpa.write("\nBegin SubModelPart {}\n  Begin SubModelPartNodes\n".format(name))
            mdpa.writelines("    {}\n".format(i) for i in ids)
            mdpa.write("  End SubModelPartNodes\n")
            if name == "load":
                mdpa.write("  Begin SubModelPartConditions\n")
                mdpa.writelines("    {}\n".format(i + 1) for i in range(len(ids)))
                mdpa.write("  End SubModelPartConditions\n")
            mdpa.write("End SubModelPart\n")


if __name__ == "__main__":
    write_mesh("panel_ssolag", "SolidShellElementSsolag3D8N", 8, 2)
    write_mesh("panel_sprism", "SolidShellElementSprism3D6N", 8, 2)
    write_mesh("panel_shell", "ShellThinElementCorotational3D4N", 16, 0)
