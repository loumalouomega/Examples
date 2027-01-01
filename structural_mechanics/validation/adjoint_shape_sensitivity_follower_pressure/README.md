# Adjoint Shape Sensitivity with Follower Pressure and Large Displacements

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`

**Source files:** [Adjoint Shape Sensitivity with Follower Pressure and Large Displacements](source)

## Case specification

The gradient of the deflection of one node with respect to the position of **all** the nodes, in two structures with large displacements and a pressure that follows the surface. The adjoint method needs only one linear problem more, for any number of nodes.

| | `panel` (3D) | `dome` (axisymmetric) |
|---|---|---|
| Geometry | Cantilever, a sector of 60 degrees of a cylinder | Spherical dome of 30 degrees, clamped at the edge |
| Radius, thickness, length | 80, 6, 200 mm | 200, 6 mm |
| Elements | 16 x 8 x 2 `TotalLagrangianElement3D8N` | 20 x 2 `AxisymTotalLagrangianElement2D8N` |
| Load | `SurfaceLoadCondition3D4N` | `AxisymLineLoadCondition2D3N` |
| `PRESSURE` | -0.06 MPa | 1.5 MPa |
| Response | Vertical displacement of the free end | Vertical displacement of the apex |

In both, E = 2000 MPa and ν = 0.35. It tests the adjoint elements and load conditions, and the sign of their sensitivities. With a pressure that follows the surface, the stiffness matrix is not symmetric, so the adjoint loads also have to be right.

`MainKratos.py` solves the nonlinear problem, copies its displacements to the adjoint model part, and solves the adjoint problem in the deformed configuration.

## Results

<img src="data/panel_sensitivity.png" width="850">

_Panel: change of the deflection when the surface moves outwards. In red, moving it outwards lifts the free end, which the pressure pushes down_

### Comparison with finite differences

All the nodes move randomly at the same time, so each row checks all the sensitivities together. The central finite differences solve the nonlinear problem again, with movements of up to 0.001 mm.

| Structure | Deflection [mm] | Adjoint | Finite differences | Relative difference |
|---|---|---|---|---|
| `panel` | -59.770 | -2.123702 | -2.123702 | 3 x 10<sup>-8</sup> |
| | | 0.891575 | 0.891573 | 2 x 10<sup>-6</sup> |
| | | -2.085515 | -2.085513 | 8 x 10<sup>-7</sup> |
| `dome` | -3.450 | -0.037246 | -0.037243 | 9 x 10<sup>-5</sup> |
| | | -0.608256 | -0.608257 | 1 x 10<sup>-6</sup> |
| | | -0.668005 | -0.668005 | 2 x 10<sup>-8</sup> |

The last check moves the nodes along the gradient, 0.02 mm at most, to reduce the deflection:

| Structure | Change of the deflection [mm] | Predicted by the adjoint [mm] |
|---|---|---|
| `panel` | 0.2945 | 0.2959 |
| `dome` | 0.0968 | 0.1029 |

The dome is close to its limit pressure (with 1.6 MPa the last step does not converge), so its response is less linear.

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if an adjoint derivative differs by more than 0.1% from the finite differences, or if the change predicted for the last check differs by more than 10%. `generate_mesh.py` writes the meshes again.
