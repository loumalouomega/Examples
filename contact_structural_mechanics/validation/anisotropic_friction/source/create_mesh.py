"""
Creates anisotropic_sliding.mdpa: a block on a base, in 3D

Usage: python3 create_mesh.py
"""

BLOCK = {"origin" : (0.1, 0.1, 0.02), "size" : (0.1, 0.1, 0.01), "divisions" : (4, 4, 1)}
BASE = {"origin" : (0.0, 0.0, 0.0), "size" : (0.3, 0.3, 0.02), "divisions" : (1, 1, 1)}

nodes, elements, conditions = [], [], []
sub_model_parts = {}

def AddGrid(name, grid, properties_id):
    """Adds a structured mesh of hexahedra, and returns the identifiers of the nodes by layer, row and column"""
    nx, ny, nz = grid["divisions"]
    first = len(nodes) + 1
    ids = [[[first + i + (nx + 1) * (j + (ny + 1) * k) for i in range(nx + 1)] for j in range(ny + 1)] for k in range(nz + 1)]
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                nodes.append([x0 + l * n/d for x0, l, n, d in zip(grid["origin"], grid["size"], (i, j, k), (nx, ny, nz))])
    first_element = len(elements) + 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                elements.append([properties_id] + [ids[k + c][j + b][i + a] for c in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))])
    sub_model_parts[name] = (range(first, len(nodes) + 1), range(first_element, len(elements) + 1), [])
    return ids

def AddSurface(name, condition_name, layer, upwards):
    """Adds the conditions of a horizontal surface, with the normal upwards or downwards"""
    first_condition = len(conditions) + 1
    for j in range(len(layer) - 1):
        for i in range(len(layer[0]) - 1):
            ids = [layer[j][i], layer[j][i + 1], layer[j + 1][i + 1], layer[j + 1][i]]
            conditions.append((condition_name, ids if upwards else ids[::-1]))
    sub_model_parts[name] = ([node for row in layer for node in row], [], range(first_condition, len(conditions) + 1))

base = AddGrid("Base", BASE, 1)
block = AddGrid("Block", BLOCK, 2)
AddSurface("Top", "SurfaceLoadCondition3D4N", block[-1], True)
AddSurface("SlaveSurface", "SurfaceCondition3D4N", block[0], False)
AddSurface("MasterSurface", "SurfaceCondition3D4N", base[-1], True)
sub_model_parts["BaseBottom"] = ([node for row in base[0] for node in row], [], [])

with open("anisotropic_sliding.mdpa", "w") as mdpa:
    for i in range(3):
        mdpa.write("Begin Properties {}\nEnd Properties\n\n".format(i))
    mdpa.write("Begin Nodes\n")
    for i, coordinates in enumerate(nodes):
        mdpa.write("    {} {:.10g} {:.10g} {:.10g}\n".format(i + 1, *coordinates))
    mdpa.write("End Nodes\n\nBegin Elements TotalLagrangianElement3D8N\n")
    for i, element in enumerate(elements):
        mdpa.write("    {} {}\n".format(i + 1, " ".join(map(str, element))))
    mdpa.write("End Elements\n\n")
    for name in dict.fromkeys(name for name, _ in conditions):
        mdpa.write("Begin Conditions {}\n".format(name))
        for i, (condition_name, ids) in enumerate(conditions):
            if condition_name == name:
                mdpa.write("    {} 0 {}\n".format(i + 1, " ".join(map(str, ids))))
        mdpa.write("End Conditions\n\n")
    for name, entities in sub_model_parts.items():
        mdpa.write("Begin SubModelPart {}\n".format(name))
        for entity, ids in zip(("Nodes", "Elements", "Conditions"), entities):
            mdpa.write("    Begin SubModelPart{}\n".format(entity))
            mdpa.writelines("        {}\n".format(i) for i in ids)
            mdpa.write("    End SubModelPart{}\n".format(entity))
        mdpa.write("End SubModelPart\n\n")
