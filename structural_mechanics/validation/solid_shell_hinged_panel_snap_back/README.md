# Hinged Cylindrical Panel with Snap-Back (Solid-Shell Elements)

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`

**Source files:** [Hinged Cylindrical Panel with Snap-Back (Solid-Shell Elements)](source)

## Case specification

A shallow cylindrical panel with a concentrated load at its centre [1, 2]. The two straight edges are hinged and the two curved edges are free. After the limit load, the load **and** the deflection of the loaded point go backwards (snap-back), so neither load control nor displacement control can follow the path. The arc-length strategy does.

| | |
|---|---|
| Radius | 2540 mm |
| Angle of the panel | 0.2 rad |
| Length | 508 mm |
| Thickness | 6.35 mm |
| Young's modulus | 3102.75 MPa |
| Poisson's ratio | 0.3 |

One quarter is modelled, with symmetry conditions. The hinge is in the middle surface, so the solid-shell meshes have two layers.

| Variant | Element | Mesh |
|---|---|---|
| `ssolag` | `SolidShellElementSsolag3D8N` | 8 x 8 x 2 |
| `sprism` | `SolidShellElementSprism3D6N` | 8 x 8 x 2 (x 2 prisms) |
| `shell` | `ShellThinElementCorotational3D4N` (comparison) | 16 x 16 |

It tests both solid-shell elements with large displacements, and the `ArcLengthStrategy` in two load limit points and two displacement limit points.

## Results

<img src="data/equilibrium_path.png" width="850">

_Load against the deflection of the loaded point (A) and of the centre of the free edge (B)_

<img src="data/deformed_shapes.png" width="650">

_Middle surface of the `ssolag` variant. The vertical scale is enlarged_

| Variant | Steps | Upper limit load [N] | Lower limit load [N] | Snap-back of A [mm] |
|---|---|---|---|---|
| `shell` | 47 | 587.1 | -386.2 | 2.60 |
| `ssolag` | 47 | 587.4 | -367.2 | 2.52 |
| `sprism` | 47 | 581.8 | -367.3 | 2.50 |

These are the largest and smallest loads of the calculated steps, without interpolation. The Abaqus manual [3] gives about 600 N and -380 N for this panel.

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if a solid-shell element differs from the shell by more than 2% in the upper limit load or 8% in the lower one and in the snap-back. `generate_mesh.py` writes the meshes again.

## References

[1] A.B. Sabir, A.C. Lock. The application of finite elements to the large deflection geometrically non-linear behaviour of cylindrical shells. _Variational Methods in Engineering_, 1972.

[2] K.Y. Sze, X.H. Liu, S.H. Lo. Popular benchmark problems for geometric nonlinear analysis of shells. _Finite Elements in Analysis and Design_, 2004, vol. 40, pp. 1551-1569.

[3] [Abaqus Benchmarks Manual: Snap-through of a shallow, cylindrical roof under a point load](https://abaqus-docs.mit.edu/2017/English/SIMACAEBMKRefMap/simabmk-c-roofsnapthrough.htm)
