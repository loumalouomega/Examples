# Slit Annular Plate with a Line Load (Solid-Shell Elements)

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`

**Source files:** [Slit Annular Plate with a Line Load (Solid-Shell Elements)](source)

## Case specification

A thin ring cut along one radius [1]. One side of the cut is clamped and the other one is lifted by a vertical line load of 0.8 per unit length. The displacements are larger than the plate itself, with large rotations and bending and torsion at the same time. The thickness is 1/133 of the width, so the solid-shell elements lock without their assumed strains.

| | |
|---|---|
| Inner and outer radius | 6, 10 |
| Thickness | 0.03 |
| Young's modulus | 21 x 10<sup>6</sup> |
| Poisson's ratio | 0 |
| Line load | 0.8, in 50 steps |

All the variants have 10 elements along the radius and 72 along the angle. The solid-shell meshes have **one** element through the thickness, and the load is shared by the edges of both faces.

| Variant | Element |
|---|---|
| `ssolag` | `SolidShellElementSsolag3D8N` |
| `sprism` | `SolidShellElementSprism3D6N` (two prisms for each hexahedron) |
| `shell` | `ShellThinElementCorotational3D4N` (comparison) |

It tests the finite rotations of both solid-shell elements, their behaviour without locking, and the convergence of Newton's method with very thin elements.

## Results

<img src="data/deformed_shapes.png" width="850">

_Deformed shape of the `ssolag` variant, without enlarging the displacements_

<img src="data/load_displacement.png" width="560">

_Vertical displacement of the inner (A) and outer (B) corners of the loaded side_

| Variant | Displacement of A | Displacement of B | Iterations in the 50 steps |
|---|---|---|---|
| `shell` | 13.903 | 17.539 | 271 |
| `ssolag` | 13.827 | 17.465 | 305 |
| `sprism` | 13.737 | 17.374 | 305 |

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if a displacement of a solid-shell element differs from the shell by more than 2%. `generate_mesh.py` writes the meshes again.

## References

[1] K.Y. Sze, X.H. Liu, S.H. Lo. Popular benchmark problems for geometric nonlinear analysis of shells. _Finite Elements in Analysis and Design_, 2004, vol. 40, pp. 1551-1569.
