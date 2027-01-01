"""Writes the meshes of the 3D panel and of the axisymmetric dome (see ../README.md)"""
import math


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


def write_panel(file_name, length_divisions, arc_divisions, layers):
    """Curved cantilever panel of hexahedra: a sector of 60 degrees of a cylinder, clamped at one end"""
    length, radius, thickness, angle = 200.0, 80.0, 6.0, math.radians(60.0)
    nx, na, nt = length_divisions + 1, arc_divisions + 1, layers + 1
    node_id = lambda i, j, k: i * na * nt + j * nt + k + 1

    nodes = []
    for i in range(nx):
        for j in range(na):
            for k in range(nt):
                r = radius + thickness * (k / layers - 0.5)
                a = angle * (j / arc_divisions - 0.5)
                nodes.append((length * i / length_divisions, r * math.sin(a), r * math.cos(a) - radius))

    corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
    elements = [[node_id(i + di, j + dj, k + dk) for dk in (0, 1) for di, dj in corners]
                for i in range(length_divisions) for j in range(arc_divisions) for k in range(layers)]
    conditions = [[node_id(i + di, j + dj, layers) for di, dj in corners] for i in range(length_divisions) for j in range(arc_divisions)]
    write_mdpa(file_name, nodes, "TotalLagrangianElement3D8N", elements, "SurfaceLoadCondition3D4N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "clamped": ([node_id(0, j, k) for j in range(na) for k in range(nt)], [], []),
        "pressure": ([node_id(i, j, layers) for i in range(nx) for j in range(na)], [], range(1, len(conditions) + 1)),
        "traced_node": ([node_id(nx - 1, arc_divisions // 2, layers)], [], [])})


def write_dome(file_name, arc_divisions, thickness_divisions):
    """Meridian of a shallow spherical dome of quadrilaterals of 8 nodes, clamped at the edge. x is the radius"""
    radius, thickness, angle = 200.0, 6.0, math.radians(30.0)
    na, nt = 2 * arc_divisions + 1, 2 * thickness_divisions + 1
    nodes, ids = [], {}
    for i in range(na):
        for j in range(nt):
            if i % 2 == 0 or j % 2 == 0: # There is no node at the centre of the elements
                r = radius + thickness * (j / (nt - 1) - 0.5)
                a = angle * (1.0 - i / (na - 1))
                nodes.append((r * math.sin(a), r * math.cos(a) - radius, 0.0))
                ids[i, j] = len(nodes)

    # The arc goes from the edge to the axis
    offsets = [(0, 0), (0, 2), (2, 2), (2, 0), (0, 1), (1, 2), (2, 1), (1, 0)]
    elements = [[ids[i + di, j + dj] for di, dj in offsets] for i in range(0, na - 1, 2) for j in range(0, nt - 1, 2)]
    conditions = [[ids[i, nt - 1], ids[i + 2, nt - 1], ids[i + 1, nt - 1]] for i in range(0, na - 1, 2)]
    write_mdpa(file_name, nodes, "AxisymTotalLagrangianElement2D8N", elements, "AxisymLineLoadCondition2D3N", conditions, {
        "structure": (range(1, len(nodes) + 1), range(1, len(elements) + 1), []),
        "clamped": ([n for (i, _), n in ids.items() if i == 0], [], []),
        "axis": ([n for (i, _), n in ids.items() if i == na - 1], [], []),
        "pressure": ([n for (_, j), n in ids.items() if j == nt - 1], [], range(1, len(conditions) + 1)),
        "traced_node": ([ids[na - 1, nt - 1]], [], [])})


if __name__ == "__main__":
    write_panel("panel", 16, 8, 2)
    write_dome("dome", 20, 2)
