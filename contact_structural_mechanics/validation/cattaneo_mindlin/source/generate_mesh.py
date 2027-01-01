"""Generates cattaneo_mindlin.mdpa: a section of a cylinder over a block, both refined in the contact zone. Units: mm, N, MPa"""
import math

RADIUS = 50.0
HALF_WIDTH = 20.0
HEIGHT = 20.0
REFINED_HALF_WIDTH = 1.6 # The half-width of the contact is 1 mm approximately

def Graded(refined_length, total_length, size, ratio):
    """Coordinates from zero, with a constant size up to refined_length. The size grows with the ratio up to total_length"""
    divisions = round(refined_length / size)
    x = [refined_length * i / divisions for i in range(divisions + 1)] if divisions else [0.0]
    last = size
    while x[-1] < total_length:
        last *= ratio
        x.append(x[-1] + last)
    if len(x) > divisions + 2 and total_length - x[-2] < 0.5 * last: # Without a thin last element
        x.pop()
    scale = (total_length - refined_length) / (x[-1] - refined_length)
    return [c if c <= refined_length else refined_length + scale * (c - refined_length) for c in x]

def Generate(file_name, size_cylinder = 0.1, size_block = 0.08, ratio = 1.25):
    nodes, elements, faces, sets = [], [], [], {}
    for name, size, sign in (("Block", size_block, -1.0), ("Cylinder", size_cylinder, 1.0)):
        x = Graded(REFINED_HALF_WIDTH, HALF_WIDTH, size, ratio)
        x = [-c for c in reversed(x[1:])] + x
        depth = [c / HEIGHT for c in Graded(4 * size, HEIGHT, size, ratio)]
        first = len(nodes) + 1
        for d in depth:
            for c in x:
                surface = RADIUS - math.sqrt(RADIUS**2 - c**2) if name == "Cylinder" else 0.0
                nodes.append((c, surface + d * (sign * HEIGHT - surface)))
        Id = lambda i, j: first + j * len(x) + i
        ids = []
        for j in range(len(depth) - 1):
            for i in range(len(x) - 1):
                connectivity = [Id(i, j), Id(i + 1, j), Id(i + 1, j + 1), Id(i, j + 1)]
                elements.append((name, connectivity if sign > 0.0 else connectivity[::-1]))
                ids.append(len(elements))
        number_faces = len(faces)
        for i in range(len(x) - 1): # The normal points outwards
            faces.append([Id(i, 0), Id(i + 1, 0)] if sign > 0.0 else [Id(i + 1, 0), Id(i, 0)])
        sets[name] = (range(first, len(nodes) + 1), ids, [])
        sets[name + "_Contact"] = ([Id(i, 0) for i in range(len(x))], [], range(number_faces + 1, len(faces) + 1))
        sets[name + "_Support"] = ([Id(i, len(depth) - 1) for i in range(len(x))], [], [])
    with open(file_name, "w") as f:
        f.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        for i, (x, y) in enumerate(nodes):
            f.write(f"    {i + 1} {x:.10f} {y:.10f} 0.0\n")
        f.write("End Nodes\n\nBegin Elements SmallDisplacementElement2D4N\n")
        for i, (_, connectivity) in enumerate(elements):
            f.write(f"    {i + 1} 0 {' '.join(map(str, connectivity))}\n")
        f.write("End Elements\n\nBegin Conditions LineCondition2D2N\n")
        for i, face in enumerate(faces):
            f.write(f"    {i + 1} 0 {' '.join(map(str, face))}\n")
        f.write("End Conditions\n")
        sets["Contact_Part"] = ([*sets["Block_Contact"][0], *sets["Cylinder_Contact"][0]], [], range(1, len(faces) + 1))
        for name, (node_ids, element_ids, condition_ids) in sets.items():
            f.write(f"\nBegin SubModelPart {name}\n    Begin SubModelPartNodes\n")
            f.writelines(f"        {i}\n" for i in node_ids)
            f.write("    End SubModelPartNodes\n    Begin SubModelPartElements\n")
            f.writelines(f"        {i}\n" for i in element_ids)
            f.write("    End SubModelPartElements\n    Begin SubModelPartConditions\n")
            f.writelines(f"        {i}\n" for i in condition_ids)
            f.write("    End SubModelPartConditions\nEnd SubModelPart\n")
    return len(nodes), len(elements)

if __name__ == "__main__":
    print("Nodes: %d. Elements: %d" % Generate("cattaneo_mindlin.mdpa"))
