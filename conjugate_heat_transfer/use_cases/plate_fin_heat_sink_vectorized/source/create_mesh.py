import itertools

import numpy as np


def CreateBoxMesh(axes):
    """Nodes and tetrahedra (six per cell) of a structured mesh with the given coordinates along each axis."""
    sizes = [len(axis) for axis in axes]
    X = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    index = np.arange(len(X)).reshape(sizes)
    tetrahedra = []
    for permutation in itertools.permutations(range(3)):
        corner = [0, 0, 0]
        vertices = [index[:-1, :-1, :-1].ravel()]
        for direction in permutation:
            corner[direction] = 1
            vertices.append(index[tuple(slice(c, n - 1 + c) for c, n in zip(corner, sizes))].ravel())
        # Exchange two nodes of the odd permutations, so all the volumes are positive
        if np.linalg.det(np.eye(3)[list(permutation)]) < 0.0:
            vertices[1], vertices[2] = vertices[2], vertices[1]
        tetrahedra.append(np.stack(vertices, axis=1))
    return X, np.concatenate(tetrahedra)


def GetBoundaryFaces(tetrahedra):
    """Faces that belong to a single tetrahedron, with outward normal."""
    faces = np.concatenate([tetrahedra[:, f] for f in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))])
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    return faces[first[count == 1]]


def WriteMdpa(filename, X, volumes, surfaces, points):
    """volumes, surfaces and points are dictionaries with the tetrahedra, triangles and nodes of each sub model part."""
    with open(filename + ".mdpa", "w") as f:
        f.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 0\nEnd Properties\n\nBegin Nodes\n")
        f.writelines(f"{i} {x:.10g} {y:.10g} {z:.10g}\n" for i, (x, y, z) in enumerate(X, 1))
        f.write("End Nodes\n\n")
        ids, next_id = {}, 1
        for geometry, groups in (("Tetrahedra3D4", volumes), ("Triangle3D3", surfaces)):
            f.write(f"Begin Geometries {geometry}\n")
            for name, connectivity in groups.items():
                ids[name] = range(next_id, next_id + len(connectivity))
                f.writelines(f"{i} {' '.join(map(str, nodes))}\n" for i, nodes in zip(ids[name], connectivity + 1))
                next_id += len(connectivity)
            f.write("End Geometries\n\n")
        for name, connectivity in {**volumes, **surfaces, **points}.items():
            f.write(f"Begin SubModelPart {name}\n    Begin SubModelPartNodes\n")
            f.writelines(f"    {node + 1}\n" for node in np.unique(connectivity))
            f.write("    End SubModelPartNodes\n    Begin SubModelPartGeometries\n")
            f.writelines(f"    {i}\n" for i in ids.get(name, ()))
            f.write("    End SubModelPartGeometries\nEnd SubModelPart\n\n")


def CreateMesh(filename="heat_sink"):
    """
    Periodic cell of the heat sink, from the middle of a fin (z = 0) to the middle of the gap (z = 3 mm).

    Channel of 80 x 20 mm. Base of 20 x 2 mm starting in x = 15 mm, with a fin of 10 mm of height and 1 mm of thickness.
    """
    interval = lambda *points: np.concatenate([np.linspace(a, b, n + 1)[1 if i > 0 else 0:] for i, (a, b, n) in enumerate(points)])
    axes = [1.0e-3 * interval((0.0, 15.0, 12), (15.0, 35.0, 20), (35.0, 50.0, 12), (50.0, 80.0, 15)),
            1.0e-3 * interval((0.0, 2.0, 2), (2.0, 12.0, 12), (12.0, 20.0, 7)),
            1.0e-3 * interval((0.0, 0.5, 1), (0.5, 1.7, 3), (1.7, 3.0, 2))]
    X, tetrahedra = CreateBoxMesh(axes)
    x, y, z = 1.0e3 * X[tetrahedra].mean(axis=1).T
    is_solid = (x > 15.0) & (x < 35.0) & ((y < 2.0) | ((y < 12.0) & (z < 0.5)))
    fluid, solid = tetrahedra[~is_solid], tetrahedra[is_solid]

    faces = GetBoundaryFaces(tetrahedra)
    x, y, z = 1.0e3 * X[faces].mean(axis=1).T
    tolerance = 1.0e-6
    bottom, chip = y < tolerance, (y < tolerance) & (x > 15.0) & (x < 35.0)
    surfaces = {"Inlet": x < tolerance, "Outlet": x > 80.0 - tolerance, "Bottom": bottom & ~chip, "Chip": chip,
        "Top": y > 20.0 - tolerance, "Symmetry": (z < tolerance) | (z > 3.0 - tolerance)}
    WriteMdpa(filename, X, {"Fluid": fluid, "Solid": solid}, {name: faces[mask] for name, mask in surfaces.items()}, {})


if __name__ == "__main__":
    CreateMesh()
