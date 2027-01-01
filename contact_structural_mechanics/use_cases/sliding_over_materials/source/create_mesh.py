"""
Creates sliding_over_materials.mdpa: a block over a strip of two materials, with a lubricated zone, in 2D

Usage: python3 create_mesh.py
"""

STRIP_LENGTH, STRIP_HEIGHT, STRIP_SIZE = 0.12, 0.01, 1.2e-3
MATERIAL_CHANGE = 0.06       # Steel before, and aluminium after
OIL_ZONE = (0.03, 0.045)
BLOCK_LENGTH, BLOCK_HEIGHT, BLOCK_SIZE = 0.02, 0.005, 1.0e-3
BLOCK_POSITION = 2.0e-3      # Of the left side

nodes, elements, conditions = [], [], []
sub_model_parts = {}

def AddGrid(name, rows_coordinates, properties_id):
    """Adds a structured mesh of quadrilaterals, given the coordinates by rows from the bottom, and returns the nodes by rows"""
    rows = []
    for row in rows_coordinates:
        rows.append(range(len(nodes) + 1, len(nodes) + len(row) + 1))
        nodes.extend(row)
    first_element = len(elements) + 1
    for lower, upper in zip(rows[:-1], rows[1:]):
        for i in range(len(lower) - 1):
            elements.append((properties_id, lower[i], lower[i + 1], upper[i + 1], upper[i]))
    sub_model_parts[name] = ([node for row in rows for node in row], range(first_element, len(elements) + 1), [])
    return rows

def AddSurface(name, row):
    first_condition = len(conditions) + 1
    conditions.extend(zip(row[:-1], row[1:]))
    sub_model_parts[name] = (row, [], range(first_condition, len(conditions) + 1))

def Positions(start, length, size):
    number = round(length/size)
    return [start + length * i/number for i in range(number + 1)]

strip_y = Positions(-STRIP_HEIGHT, STRIP_HEIGHT, 2.5e-3)
AddStrip = lambda name, start, end, properties_id: AddGrid(name, [[(x, y) for x in Positions(start, end - start, STRIP_SIZE)] for y in strip_y], properties_id)
steel = AddStrip("Steel", 0.0, MATERIAL_CHANGE, 1)

# The aluminium shares the nodes of the interface with the steel
first_node = len(nodes)
aluminium = AddStrip("Aluminium", MATERIAL_CHANGE, STRIP_LENGTH, 2)
shared = {row[0] : steel_row[-1] for row, steel_row in zip(aluminium, steel)}
new_ids, kept_nodes = {}, nodes[:first_node]
for i in range(first_node + 1, len(nodes) + 1):
    if i not in shared:
        kept_nodes.append(nodes[i - 1])
        new_ids[i] = len(kept_nodes)
new_ids.update(shared)
nodes[:] = kept_nodes
elements[:] = [(element[0], *(new_ids.get(i, i) for i in element[1:])) for element in elements]
aluminium = [[new_ids[i] for i in row] for row in aluminium]
sub_model_parts["Aluminium"] = ([i for row in aluminium for i in row], sub_model_parts["Aluminium"][1], [])

block = AddGrid("Block", [[(x, y) for x in Positions(BLOCK_POSITION, BLOCK_LENGTH, BLOCK_SIZE)] for y in Positions(0.0, BLOCK_HEIGHT, 1.25e-3)], 3)
strip_surface = list(steel[-1]) + list(aluminium[-1])[1:]
AddSurface("BlockSurface", block[0])
AddSurface("StripSurface", strip_surface[::-1])
sub_model_parts["OilZone"] = ([i for i in strip_surface if OIL_ZONE[0] - 1.0e-9 < nodes[i - 1][0] < OIL_ZONE[1] + 1.0e-9], [], [])
sub_model_parts["BlockTop"] = (block[-1], [], [])
sub_model_parts["StripBottom"] = (list(steel[0]) + list(aluminium[0])[1:], [], [])

with open("sliding_over_materials.mdpa", "w") as mdpa:
    for i in range(4):
        mdpa.write("Begin Properties {}\nEnd Properties\n\n".format(i))
    mdpa.write("Begin Nodes\n")
    for i, (x, y) in enumerate(nodes):
        mdpa.write("    {} {:.10g} {:.10g} 0.0\n".format(i + 1, x, y))
    mdpa.write("End Nodes\n\nBegin Elements SmallDisplacementElement2D4N\n")
    for i, element in enumerate(elements):
        mdpa.write("    {} {} {} {} {} {}\n".format(i + 1, *element))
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
