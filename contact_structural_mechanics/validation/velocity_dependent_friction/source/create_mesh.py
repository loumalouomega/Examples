"""
Creates spring_slider.mdpa: a block on a base, pulled by horizontal springs (trusses) in its left side. The other
end of the springs is the loading point

Usage: python3 create_mesh.py
"""

BLOCK = {"x0" : 0.1, "y0" : 0.02, "lx" : 0.1, "ly" : 0.02, "nx" : 10, "ny" : 2}
BASE = {"x0" : 0.0, "y0" : 0.0, "lx" : 0.3, "ly" : 0.02, "nx" : 1, "ny" : 1} # One element, so the block does not slide over nodes

nodes, elements, conditions = [], [], []
sub_model_parts = {}

def AddGrid(name, grid, properties_id):
    """Adds a structured mesh of quadrilaterals, and returns the nodes by rows from the bottom"""
    first = len(nodes) + 1
    rows = [[first + i + j * (grid["nx"] + 1) for i in range(grid["nx"] + 1)] for j in range(grid["ny"] + 1)]
    for j in range(grid["ny"] + 1):
        for i in range(grid["nx"] + 1):
            nodes.append((grid["x0"] + grid["lx"] * i/grid["nx"], grid["y0"] + grid["ly"] * j/grid["ny"]))
    first_element = len(elements) + 1
    for j in range(grid["ny"]):
        for i in range(grid["nx"]):
            elements.append(("TotalLagrangianElement2D4N", properties_id, [rows[j][i], rows[j][i + 1], rows[j + 1][i + 1], rows[j + 1][i]]))
    sub_model_parts[name] = ([node for row in rows for node in row], range(first_element, len(elements) + 1), [])
    return rows

base = AddGrid("Base", BASE, 1)
block = AddGrid("Block", BLOCK, 2)

# The springs
left_side = [row[0] for row in block]
loading_point = []
first_spring = len(elements) + 1
for node in left_side:
    x, y = nodes[node - 1]
    nodes.append((x - 0.05, y))
    loading_point.append(len(nodes))
    elements.append(("LinearTrussElement2D2N", 3, [loading_point[-1], node]))
sub_model_parts["Springs"] = (loading_point + left_side, range(first_spring, len(elements) + 1), [])
sub_model_parts["LoadingPoint"] = (loading_point, [], [])

# The conditions, with the normal outwards
def AddSurface(name, condition_name, row):
    first_condition = len(conditions) + 1
    for a, b in zip(row[:-1], row[1:]):
        conditions.append((condition_name, 0, [a, b]))
    sub_model_parts[name] = (row, [], range(first_condition, len(conditions) + 1))

AddSurface("Top", "LineLoadCondition2D2N", block[-1][::-1])
AddSurface("SlaveSurface", "LineCondition2D2N", block[0])
AddSurface("MasterSurface", "LineCondition2D2N", base[-1][::-1])
sub_model_parts["BaseBottom"] = (base[0], [], [])

with open("spring_slider.mdpa", "w") as mdpa:
    for i in range(4):
        mdpa.write("Begin Properties {}\nEnd Properties\n\n".format(i))
    mdpa.write("Begin Nodes\n")
    for i, (x, y) in enumerate(nodes):
        mdpa.write("    {} {:.10g} {:.10g} 0.0\n".format(i + 1, x, y))
    mdpa.write("End Nodes\n\n")
    for entity, entities in (("Elements", elements), ("Conditions", conditions)):
        for name in dict.fromkeys(entity_name for entity_name, _, _ in entities):
            mdpa.write("Begin {} {}\n".format(entity, name))
            for i, (entity_name, properties_id, ids) in enumerate(entities):
                if entity_name == name:
                    mdpa.write("    {} {} {}\n".format(i + 1, properties_id, " ".join(map(str, ids))))
            mdpa.write("End {}\n\n".format(entity))
    for name, entities in sub_model_parts.items():
        mdpa.write("Begin SubModelPart {}\n".format(name))
        for entity, ids in zip(("Nodes", "Elements", "Conditions"), entities):
            mdpa.write("    Begin SubModelPart{}\n".format(entity))
            mdpa.writelines("        {}\n".format(i) for i in ids)
            mdpa.write("    End SubModelPart{}\n".format(entity))
        mdpa.write("End SubModelPart\n\n")
