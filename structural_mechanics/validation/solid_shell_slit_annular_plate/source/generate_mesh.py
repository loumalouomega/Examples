"""Writes the meshes of the slit annular plate (see ../README.md)"""
import math

INNER_RADIUS = 6.0
OUTER_RADIUS = 10.0
THICKNESS = 0.03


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


def write_plate(file_name, element_name, radial_divisions, angular_divisions, layers):
    """The slit is at the angle zero: the first side is clamped and the last one is loaded. layers = 0 writes a shell"""
    nr, na = radial_divisions + 1, angular_divisions + 1
    levels = layers + 1
    node_id = lambda i, j, k: k * nr * na + j * nr + i + 1

    nodes = []
    for k in range(levels):
        z = THICKNESS * (k / layers - 0.5) if layers > 0 else 0.0
        for j in range(na):
            angle = 2.0 * math.pi * j / angular_divisions
            for i in range(nr):
                radius = INNER_RADIUS + (OUTER_RADIUS - INNER_RADIUS) * i / radial_divisions
                nodes.append((radius * math.cos(angle), radius * math.sin(angle), z))

    elements = []
    for k in range(max(layers, 1)):
        for j in range(angular_divisions):
            for i in range(radial_divisions):
                face = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                if layers == 0:
                    elements.append([node_id(*p, 0) for p in face])
                elif element_name.endswith("3D8N"):
                    elements.append([node_id(*p, k) for p in face] + [node_id(*p, k + 1) for p in face])
                else: # Two prisms
                    for triangle in ([face[0], face[1], face[2]], [face[0], face[2], face[3]]):
                        elements.append([node_id(*p, k) for p in triangle] + [node_id(*p, k + 1) for p in triangle])

    # The line load is shared by the edges of the lower and upper faces
    loaded_levels = sorted({0, layers})
    conditions = [[node_id(i, na - 1, k), node_id(i + 1, na - 1, k)] for k in loaded_levels for i in range(radial_divisions)]

    write_mdpa(file_name, nodes, element_name, elements, "LineLoadCondition3D2N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "clamped": ([node_id(i, 0, k) for k in range(levels) for i in range(nr)], [], []),
        "loaded": ([node_id(i, na - 1, k) for k in loaded_levels for i in range(nr)], [], range(1, len(conditions) + 1)),
        "point_A": ([node_id(0, na - 1, k) for k in loaded_levels], [], []),
        "point_B": ([node_id(nr - 1, na - 1, k) for k in loaded_levels], [], [])})


if __name__ == "__main__":
    write_plate("plate_ssolag", "SolidShellElementSsolag3D8N", 10, 72, 1)
    write_plate("plate_sprism", "SolidShellElementSprism3D6N", 10, 72, 1)
    write_plate("plate_shell", "ShellThinElementCorotational3D4N", 10, 72, 0)
