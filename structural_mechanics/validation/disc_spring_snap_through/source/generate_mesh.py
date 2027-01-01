"""Writes the meshes of the cross-section of the disc spring (see ../README.md)"""
import math

OUTER_DIAMETER = 100.0 # [mm]
INNER_DIAMETER = 50.0  # [mm]
THICKNESS = 1.0        # [mm]
CONE_HEIGHT = 3.0      # Free height without the thickness [mm]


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


def write_spring(file_name, element_name, radial_divisions, thickness_divisions):
    """Quadrilaterals of 8 nodes. x is the radius and y the axis"""
    nr, nt = 2 * radial_divisions + 1, 2 * thickness_divisions + 1
    slope = math.atan2(CONE_HEIGHT, 0.5 * (OUTER_DIAMETER - INNER_DIAMETER))
    nodes, ids = [], {}
    for j in range(nt):
        for i in range(nr):
            if i % 2 == 0 or j % 2 == 0: # There is no node at the centre of the elements
                radius = 0.5 * (INNER_DIAMETER + (OUTER_DIAMETER - INNER_DIAMETER) * i / (nr - 1))
                height = CONE_HEIGHT * (1.0 - i / (nr - 1))
                normal = THICKNESS * (j / (nt - 1) - 0.5)
                nodes.append((radius + normal * math.sin(slope), height + normal * math.cos(slope), 0.0))
                ids[i, j] = len(nodes)

    offsets = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    elements = [[ids[i + di, j + dj] for di, dj in offsets] for j in range(0, nt - 1, 2) for i in range(0, nr - 1, 2)]

    # It is supported at the lower outer corner and loaded at the upper inner one
    support, load = ids[nr - 1, 0], ids[0, nt - 1]
    write_mdpa(file_name, nodes, element_name, elements, "AxisymPointLoadCondition2D1N", [[load]], {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "support": ([support], [], []),
        "load": ([load], [], [1])})


if __name__ == "__main__":
    write_spring("spring_total_lagrangian", "AxisymTotalLagrangianElement2D8N", 20, 2)
    write_spring("spring_updated_lagrangian", "AxisymUpdatedLagrangianElement2D8N", 20, 2)
