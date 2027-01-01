"""
Creates fretting_wear.mdpa: a cylindrical pad on a flat specimen, in 2D, refined in the contact

Usage: python3 create_mesh.py
"""
from math import sqrt

RADIUS = 1.0e-2
HALF_WIDTH = 1.0e-3     # Of the pad. The specimen is 1.5 times wider
HEIGHT = 1.0e-3         # Of both bodies
CONTACT_HALF_WIDTH = 2.0e-4 # The refined zone
CONTACT_SIZE = 1.0e-5

def Grading(start, end, first_size, ratio):
    """Positions from start to end, with elements which grow from the first size"""
    positions, size = [start], first_size
    while positions[-1] + 1.5 * size < end:
        positions.append(positions[-1] + size)
        size *= ratio
    return positions + [end]

def HorizontalPositions(half_width):
    number = round(CONTACT_HALF_WIDTH/CONTACT_SIZE)
    right = [CONTACT_HALF_WIDTH * i/number for i in range(number)] + Grading(CONTACT_HALF_WIDTH, half_width, CONTACT_SIZE, 1.4)
    return [-x for x in right[:0:-1]] + right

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

# The elements of both surfaces have the same size
depths = Grading(0.0, HEIGHT, CONTACT_SIZE, 1.3)
pad_x = HorizontalPositions(HALF_WIDTH)
specimen_x = HorizontalPositions(1.5 * HALF_WIDTH)
profile = [RADIUS - sqrt(RADIUS**2 - x**2) for x in pad_x]
specimen = AddGrid("Specimen", [[(x, -y) for x in specimen_x] for y in depths[::-1]], 1)
pad = AddGrid("Pad", [[(x, y0 + y/HEIGHT * (HEIGHT - y0)) for x, y0 in zip(pad_x, profile)] for y in depths], 2)
AddSurface("PadSurface", pad[0])
AddSurface("SpecimenSurface", specimen[-1][::-1])
sub_model_parts["PadTop"] = (pad[-1], [], [])
sub_model_parts["SpecimenBottom"] = (specimen[0], [], [])

with open("fretting_wear.mdpa", "w") as mdpa:
    for i in range(3):
        mdpa.write("Begin Properties {}\nEnd Properties\n\n".format(i))
    mdpa.write("Begin Nodes\n")
    for i, (x, y) in enumerate(nodes):
        mdpa.write("    {} {:.10g} {:.10g} 0.0\n".format(i + 1, x, y))
    mdpa.write("End Nodes\n\nBegin Elements TotalLagrangianElement2D4N\n")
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
