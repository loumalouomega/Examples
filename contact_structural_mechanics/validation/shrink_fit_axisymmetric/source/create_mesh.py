"""Creates shrink_fit.mdpa: a shaft inside of a hub with non-matching meshes and an initial interference

The X axis is the radial direction and the Y axis is the axis of revolution.
"""
import numpy as np

INNER_RADIUS = 0.05   # Radius of the hole of the hub
OUTER_RADIUS = 0.10   # External radius of the hub
LENGTH = 0.10
INTERFERENCE = 5.0e-5 # Difference between the radius of the shaft and the hole of the hub


def CreateMesh(name):
    nodes, elements, sub_model_parts = [], [], {}

    def AddBlock(body, x_coordinates, y_coordinates):
        ids = np.zeros((len(x_coordinates), len(y_coordinates)), dtype=int)
        for i, x in enumerate(x_coordinates):
            for j, y in enumerate(y_coordinates):
                nodes.append((x, y))
                ids[i, j] = len(nodes)
        first_element = len(elements) + 1
        for i in range(len(x_coordinates) - 1):
            for j in range(len(y_coordinates) - 1):
                elements.append((ids[i, j], ids[i + 1, j], ids[i + 1, j + 1], ids[i, j + 1]))
        sub_model_parts["Parts_" + body] = (ids.flatten(), range(first_element, len(elements) + 1))
        return ids

    shaft = AddBlock("shaft", np.linspace(0.0, INNER_RADIUS + INTERFERENCE, 21), np.linspace(0.0, LENGTH, 41))
    hub = AddBlock("hub", np.linspace(INNER_RADIUS, OUTER_RADIUS, 25), np.linspace(0.0, LENGTH, 54))
    sub_model_parts["Symmetry_axis"] = (shaft[0, :], [])
    sub_model_parts["Shaft_base"] = (shaft[:, 0], [])
    sub_model_parts["Hub_base"] = (hub[:, 0], [])
    sub_model_parts["Contact_Part"] = (np.concatenate((shaft[-1, :], hub[0, :])), [])

    with open(name + ".mdpa", "w") as file:
        file.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        file.writelines(f"{i + 1} {x:.10g} {y:.10g} 0.0\n" for i, (x, y) in enumerate(nodes))
        file.write("End Nodes\n\nBegin Elements AxisymSmallDisplacementElement2D4N\n")
        file.writelines(f"{i + 1} 0 {' '.join(map(str, element))}\n" for i, element in enumerate(elements))
        file.write("End Elements\n\n")
        for sub_model_part, (node_ids, element_ids) in sub_model_parts.items():
            file.write(f"Begin SubModelPart {sub_model_part}\n    Begin SubModelPartNodes\n")
            file.writelines(f"        {i}\n" for i in sorted(node_ids))
            file.write("    End SubModelPartNodes\n    Begin SubModelPartElements\n")
            file.writelines(f"        {i}\n" for i in element_ids)
            file.write("    End SubModelPartElements\nEnd SubModelPart\n\n")


if __name__ == "__main__":
    CreateMesh("shrink_fit")
