"""Writes the mesh of an eighth of a thick spherical shell (see ../README.md)"""
import math

INNER_RADIUS = 10.0 # [mm]
OUTER_RADIUS = 12.0 # [mm]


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


def write_sphere(file_name, element_name, divisions, layers):
    """Each face of the cube (1, 1, 1) has divisions x divisions elements and is projected to the sphere"""
    nodes, ids = [], {}

    def node_id(point, layer):
        """The point has integer coordinates between zero and divisions, with one of them equal to divisions"""
        if (point, layer) not in ids:
            direction = [math.tan(0.25 * math.pi * p / divisions) for p in point]
            norm = math.sqrt(sum(d * d for d in direction))
            radius = INNER_RADIUS + (OUTER_RADIUS - INNER_RADIUS) * layer / layers
            nodes.append(tuple(radius * d / norm for d in direction))
            ids[point, layer] = len(nodes)
        return ids[point, layer]

    elements, conditions = [], []
    for axis in range(3):
        for i in range(divisions):
            for j in range(divisions):
                face = []
                for a, b in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)):
                    point = [0, 0, 0]
                    point[axis], point[(axis + 1) % 3], point[(axis + 2) % 3] = divisions, a, b
                    face.append(tuple(point))
                for k in range(layers):
                    elements.append([node_id(p, k) for p in face] + [node_id(p, k + 1) for p in face])
                conditions.append([node_id(p, 0) for p in face])

    write_mdpa(file_name, nodes, element_name, elements, "SurfaceLoadCondition3D4N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "inner_face": ([i for (_, k), i in ids.items() if k == 0], [], range(1, len(conditions) + 1)),
        "outer_face": ([i for (_, k), i in ids.items() if k == layers], [], []),
        **{"symmetry_" + "xyz"[axis]: ([i for (p, _), i in ids.items() if p[axis] == 0], [], []) for axis in range(3)}})


if __name__ == "__main__":
    write_sphere("sphere", "TotalLagrangianQ1P0MixedElement3D8N", 6, 3)
