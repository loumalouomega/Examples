"""
Creates thermal_brake.mdpa: a brake pad over a rail, in 2D, with triangles

Usage: python3 create_mesh.py
"""

PAD = {"x0" : 0.0, "length" : 0.1, "levels" : [0.0, 0.0008, 0.002, 0.004, 0.007, 0.012], "divisions" : 20, "side" : 1}
RAIL = {"x0" : -0.6, "length" : 0.72, "levels" : [0.0, 0.0008, 0.002, 0.004, 0.007, 0.012], "divisions" : 120, "side" : -1}

nodes, elements, conditions = [], [], []
sub_model_parts = {}

def AddBody(name, body, properties_id):
    """Adds the nodes and the triangles, and returns the nodes by rows from the contact surface"""
    rows = []
    for level in body["levels"]:
        rows.append(range(len(nodes) + 1, len(nodes) + body["divisions"] + 2))
        nodes.extend((body["x0"] + body["length"] * i/body["divisions"], body["side"] * level) for i in range(body["divisions"] + 1))
    first_element = len(elements) + 1
    for lower, upper in zip(rows[:-1], rows[1:]) if body["side"] > 0 else zip(rows[1:], rows[:-1]):
        for i in range(body["divisions"]):
            if i % 2 == 0:
                elements.extend([(properties_id, lower[i], lower[i + 1], upper[i + 1]), (properties_id, lower[i], upper[i + 1], upper[i])])
            else:
                elements.extend([(properties_id, lower[i], lower[i + 1], upper[i]), (properties_id, lower[i + 1], upper[i + 1], upper[i])])
    sub_model_parts[name] = ([node for row in rows for node in row], range(first_element, len(elements) + 1), [])
    return rows

def AddSurface(name, row):
    first_condition = len(conditions) + 1
    conditions.extend(zip(row[:-1], row[1:]))
    sub_model_parts[name] = (row, [], range(first_condition, len(conditions) + 1))

rail = AddBody("Rail", RAIL, 1)
pad = AddBody("Pad", PAD, 2)
AddSurface("PadSurface", pad[0])
AddSurface("RailSurface", rail[0][::-1])
sub_model_parts["PadBack"] = (pad[-1], [], [])
sub_model_parts["RailBase"] = (rail[-1], [], [])

with open("thermal_brake.mdpa", "w") as mdpa:
    for i in range(3):
        mdpa.write("Begin Properties {}\nEnd Properties\n\n".format(i))
    mdpa.write("Begin Nodes\n")
    for i, (x, y) in enumerate(nodes):
        mdpa.write("    {} {:.10g} {:.10g} 0.0\n".format(i + 1, x, y))
    mdpa.write("End Nodes\n\nBegin Elements TotalLagrangianElement2D3N\n")
    for i, element in enumerate(elements):
        mdpa.write("    {} {} {} {} {}\n".format(i + 1, *element))
    mdpa.write("End Elements\n\nBegin Conditions LineCondition2D2N\n")
    for i, condition in enumerate(conditions):
        mdpa.write("    {} 0 {} {}\n".format(i + 1, *condition))
    mdpa.write("End Conditions\n\n")
    for name, entities in sub_model_parts.items():
        mdpa.write("Begin SubModelPart {}\n".format(name))
        for entity, ids in zip(("Nodes", "Elements", "Conditions"), entities):
            mdpa.write("    Begin SubModelPart{}\n".format(entity))
            mdpa.writelines("        {}\n".format(i) for i in ids)
            mdpa.write("    End SubModelPart{}\n".format(entity))
        mdpa.write("End SubModelPart\n\n")
