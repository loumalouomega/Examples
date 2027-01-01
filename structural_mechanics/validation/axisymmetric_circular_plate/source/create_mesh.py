"""Creates circular_plate.mdpa: a clamped circular plate, modelled with axisymmetric 8 nodes quadrilaterals

The X axis is the radial direction and the Y axis is the axis of revolution.
"""
import numpy as np

RADIUS = 1.0
THICKNESS = 0.02
RADIAL_DIVISIONS = 50
THICKNESS_DIVISIONS = 2


def CreateMesh(name):
    nodes, ids = [], {}
    for i in range(2 * RADIAL_DIVISIONS + 1):
        for j in range(2 * THICKNESS_DIVISIONS + 1):
            if i % 2 == 0 or j % 2 == 0: # There is no node in the center of the elements
                nodes.append((RADIUS * i / (2 * RADIAL_DIVISIONS), THICKNESS * (j / (2 * THICKNESS_DIVISIONS) - 0.5)))
                ids[i, j] = len(nodes)

    position = [(0,0), (2,0), (2,2), (0,2), (1,0), (2,1), (1,2), (0,1)]
    elements = [[ids[2 * i + a, 2 * j + b] for a, b in position] for i in range(RADIAL_DIVISIONS) for j in range(THICKNESS_DIVISIONS)]
    top = 2 * THICKNESS_DIVISIONS
    conditions = [[ids[2 * i, top], ids[2 * i + 2, top], ids[2 * i + 1, top]] for i in range(RADIAL_DIVISIONS)]

    sub_model_parts = {
        "Parts_plate"   : (ids.values(), range(1, len(elements) + 1), []),
        "Symmetry_axis" : ([n for (i, _), n in ids.items() if i == 0], [], []),
        "Clamped_edge"  : ([n for (i, _), n in ids.items() if i == 2 * RADIAL_DIVISIONS], [], []),
        "Top_surface"   : ([n for (_, j), n in ids.items() if j == top], [], range(1, len(conditions) + 1)),
        "Center"        : ([ids[0, THICKNESS_DIVISIONS]], [], [])
    }

    with open(name + ".mdpa", "w") as file:
        file.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        file.writelines(f"{i + 1} {x:.10g} {y:.10g} 0.0\n" for i, (x, y) in enumerate(nodes))
        file.write("End Nodes\n\nBegin Elements AxisymTotalLagrangianElement2D8N\n")
        file.writelines(f"{i + 1} 0 {' '.join(map(str, element))}\n" for i, element in enumerate(elements))
        file.write("End Elements\n\nBegin Conditions AxisymLineLoadCondition2D3N\n")
        file.writelines(f"{i + 1} 0 {' '.join(map(str, condition))}\n" for i, condition in enumerate(conditions))
        file.write("End Conditions\n\n")
        for sub_model_part, entities in sub_model_parts.items():
            file.write(f"Begin SubModelPart {sub_model_part}\n")
            for entity, entity_ids in zip(("Nodes", "Elements", "Conditions"), entities):
                file.write(f"    Begin SubModelPart{entity}\n")
                file.writelines(f"        {i}\n" for i in sorted(entity_ids))
                file.write(f"    End SubModelPart{entity}\n")
            file.write("End SubModelPart\n\n")


if __name__ == "__main__":
    CreateMesh("circular_plate")
