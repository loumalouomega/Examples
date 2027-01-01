"""Creates the meshes of the axisymmetric Hertz benchmarks (only numpy is required)

- hertz_sphere_plane.mdpa: A half sphere over a rigid plane
- hertz_two_spheres.mdpa: Two half spheres with non-matching meshes

The X axis is the radial direction and the Y axis is the axis of revolution.
"""
import numpy as np

RADIUS = 6.1237 # The same radius of the 3D benchmarks


def GradedDistribution(number_of_divisions, ratio):
    """Values between 0 and 1, where the last division is "ratio" times larger than the first one"""
    sizes = np.geomspace(1.0, ratio, number_of_divisions)
    return np.concatenate(([0.0], np.cumsum(sizes) / np.sum(sizes)))


def TransfiniteBlock(bottom, top, left, right):
    """Structured block from its four edges. Bottom/top go from left to right and left/right from bottom to top"""
    def Parameter(edge):
        length = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(edge, axis=0), axis=1))))
        return length / length[-1]
    u_bottom, u_top, v_left, v_right = (Parameter(edge) for edge in (bottom, top, left, right))
    points = np.zeros((len(bottom), len(left), 2))
    for i in range(len(bottom)):
        for j in range(len(left)):
            # Intersection of the two straight lines in the parametric space
            du, dv = u_top[i] - u_bottom[i], v_right[j] - v_left[j]
            u = (u_bottom[i] + v_left[j] * du) / (1.0 - du * dv)
            v = v_left[j] + u * dv
            points[i, j] = (1 - v) * bottom[i] + v * top[i] + (1 - u) * left[j] + u * right[j] \
                - ((1 - u) * (1 - v) * bottom[0] + u * (1 - v) * bottom[-1] + (1 - u) * v * top[0] + u * v * top[-1])
    return points


class Mesh:
    def __init__(self):
        self.nodes = []
        self.ids = {}
        self.elements = {}   # Properties id : connectivities
        self.conditions = []
        self.sub_model_parts = {}

    def AddNode(self, point, body):
        key = (body, round(point[0], 9), round(point[1], 9))
        if key not in self.ids:
            self.nodes.append(point)
            self.ids[key] = len(self.nodes)
        return self.ids[key]

    def AddBlock(self, points, body, flip):
        ids = [[self.AddNode(point, body) for point in column] for column in points]
        for i in range(len(ids) - 1):
            for j in range(len(ids[0]) - 1):
                quad = [ids[i][j], ids[i + 1][j], ids[i + 1][j + 1], ids[i][j + 1]]
                self.elements.setdefault(body, []).append(quad[::-1] if flip else quad)
        return ids

    def Write(self, name):
        with open(name + ".mdpa", "w") as file:
            file.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
            for i, (x, y) in enumerate(self.nodes):
                file.write(f"{i + 1} {x:.10g} {y:.10g} 0.0\n")
            file.write("End Nodes\n\n")
            element_id, element_ids = 0, {}
            for body, connectivities in self.elements.items():
                file.write("Begin Elements AxisymSmallDisplacementElement2D4N\n")
                element_ids[body] = []
                for connectivity in connectivities:
                    element_id += 1
                    element_ids[body].append(element_id)
                    file.write(f"{element_id} 0 {' '.join(map(str, connectivity))}\n")
                file.write("End Elements\n\n")
            file.write("Begin Conditions AxisymLineLoadCondition2D2N\n")
            for i, connectivity in enumerate(self.conditions):
                file.write(f"{i + 1} 0 {connectivity[0]} {connectivity[1]}\n")
            file.write("End Conditions\n\n")
            for name, (nodes, body, conditions) in self.sub_model_parts.items():
                file.write(f"Begin SubModelPart {name}\n")
                for entity, ids in (("Nodes", nodes), ("Elements", element_ids.get(body, [])), ("Conditions", conditions)):
                    file.write(f"    Begin SubModelPart{entity}\n")
                    file.writelines(f"        {i}\n" for i in sorted(ids))
                    file.write(f"    End SubModelPart{entity}\n")
                file.write("End SubModelPart\n\n")


def AddHalfSphere(mesh, body, sign, divisions_contact, divisions_depth, divisions_far, ratio):
    """Half sphere in contact with the origin (sign = 1 upper, sign = -1 lower). Three blocks refined towards the contact

    Returns the ids of the nodes in the spherical surface, in the base and in the axis
    """
    center = np.array([0.0, RADIUS])
    def Arc(angles):
        return center + RADIUS * np.column_stack((np.sin(angles), -np.cos(angles)))
    def Line(begin, end, distribution):
        return np.array([begin + t * (end - begin) for t in distribution])
    # The size grows with the distance to the contact area
    graded_contact = GradedDistribution(divisions_contact, ratio)
    graded_depth = GradedDistribution(divisions_depth, ratio)
    uniform_far = np.linspace(0.0, 1.0, divisions_far + 1)

    point_axis = np.array([0.0, 0.5 * RADIUS])
    point_base = np.array([0.5 * RADIUS, RADIUS])
    point_inner = np.array([0.42 * RADIUS, 0.58 * RADIUS])
    arc_contact = Arc(0.25 * np.pi * graded_contact)
    arc_far = Arc(0.25 * np.pi * (1.0 + uniform_far))

    axis_contact = Line(arc_contact[0], point_axis, graded_depth)
    inner_depth = Line(arc_contact[-1], point_inner, np.linspace(0.0, 1.0, divisions_depth + 1))
    axis_inner = Line(point_axis, point_inner, np.linspace(0.0, 1.0, divisions_contact + 1))
    base_inner = Line(center, point_base, np.linspace(0.0, 1.0, divisions_contact + 1))
    blocks = [
        TransfiniteBlock(arc_contact, axis_inner, axis_contact, inner_depth),
        TransfiniteBlock(arc_far, Line(point_inner, point_base, uniform_far), inner_depth, Line(arc_far[-1], point_base, np.linspace(0.0, 1.0, divisions_depth + 1))),
        TransfiniteBlock(axis_inner, base_inner, Line(point_axis, center, uniform_far), Line(point_inner, point_base, uniform_far))
    ]
    # Symmetry for the lower body
    for block in blocks:
        block[:, :, 1] *= sign
    ids = [mesh.AddBlock(block, body, sign < 0) for block in blocks]

    surface = [column[0] for column in ids[0]] + [column[0] for column in ids[1]][1:]
    base = [column[-1] for column in ids[2]] + list(reversed(ids[1][-1]))[1:]
    axis = ids[0][0] + ids[2][0][1:]
    return surface, base, axis


def BodyNodes(mesh, body):
    return {node for connectivity in mesh.elements[body] for node in connectivity}


def CreateSpherePlane():
    mesh = Mesh()
    surface, base, axis = AddHalfSphere(mesh, "sphere", 1, 70, 40, 15, 60.0)
    # The plane is completely fixed, a single row of elements is enough
    size = 0.6 * RADIUS
    columns = [[np.array([x, y]) for y in (-0.1 * RADIUS, 0.0)] for x in np.linspace(0.0, size, 13)]
    plane = mesh.AddBlock(columns, "plane", False)
    mesh.conditions = list(zip(base[1:], base[:-1]))
    contact = [node for node in surface if mesh.nodes[node - 1][0] < 0.5 * RADIUS]
    mesh.sub_model_parts = {
        "Parts_sphere": (BodyNodes(mesh, "sphere"), "sphere", []),
        "Parts_plane": (BodyNodes(mesh, "plane"), "plane", []),
        "Symmetry_axis": (axis, None, []),
        "Fixed_base": (BodyNodes(mesh, "plane"), None, []),
        "Load_surface": (base, None, range(1, len(mesh.conditions) + 1)),
        "Contact_Part": (contact + [column[-1] for column in plane], None, [])}
    mesh.Write("hertz_sphere_plane")


def CreateTwoSpheres():
    mesh = Mesh()
    surface_upper, base_upper, axis_upper = AddHalfSphere(mesh, "upper", 1, 70, 40, 15, 60.0)
    surface_lower, base_lower, axis_lower = AddHalfSphere(mesh, "lower", -1, 61, 36, 13, 60.0)
    mesh.conditions = list(zip(base_upper[1:], base_upper[:-1]))
    contact = [node for node in surface_upper + surface_lower if mesh.nodes[node - 1][0] < 0.4 * RADIUS]
    mesh.sub_model_parts = {
        "Parts_upper": (BodyNodes(mesh, "upper"), "upper", []),
        "Parts_lower": (BodyNodes(mesh, "lower"), "lower", []),
        "Symmetry_axis": (axis_upper + axis_lower, None, []),
        "Fixed_base": (base_lower, None, []),
        "Load_surface": (base_upper, None, range(1, len(mesh.conditions) + 1)),
        "Contact_Part": (contact, None, [])}
    mesh.Write("hertz_two_spheres")


if __name__ == "__main__":
    CreateSpherePlane()
    CreateTwoSpheres()
