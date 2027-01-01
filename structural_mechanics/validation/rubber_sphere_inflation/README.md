# Inflation of a Thick Rubber Sphere (Q1P0 Mixed Element)

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`, `ConstitutiveLawsApplication`

**Source files:** [Inflation of a Thick Rubber Sphere (Q1P0 Mixed Element)](source)

## Case specification

A thick rubber sphere is inflated. Its pressure has a maximum, and after it the sphere grows while the pressure decreases, as in a balloon. The material is almost incompressible, so a standard element of 8 nodes would lock.

| | |
|---|---|
| Inner and outer radius | 10, 12 mm |
| Young's modulus | 1 MPa |
| Poisson's ratio | 0.4999 |
| Element | `TotalLagrangianQ1P0MixedElement3D8N` |
| Material | `HyperElasticIsotropicQuasiIncompressibleIshochoricNeoHookean3D` |
| Mesh | An eighth of the sphere, 3 x 6 x 6 x 3 elements |

It tests the stiffness and the pressure update of the Q1P0 element, the stiffness of the follower pressure in `SurfaceLoadCondition3D4N`, and the `ArcLengthStrategy` with a load that follows a surface that becomes 7.7 times larger.

### Closed-form solution

For an incompressible neo-Hookean material with shear modulus μ:

P = 2 μ [1/λ<sub>b</sub> + 1/(4 λ<sub>b</sub><sup>4</sup>) - 1/λ<sub>a</sub> - 1/(4 λ<sub>a</sub><sup>4</sup>)]

λ<sub>a</sub> and λ<sub>b</sub> are the stretches of the inner and outer radius, and λ<sub>b</sub>³ = 1 + (λ<sub>a</sub>³ - 1) (R<sub>a</sub>/R<sub>b</sub>)³. The maximum pressure is 75.05 kPa, for λ<sub>a</sub> = 1.470.

### Variants

- `load_control`: the pressure increases to 73 kPa, 97% of the maximum. It cannot go beyond the maximum.
- `arc_length`: the arc-length strategy passes the maximum and continues while the pressure decreases, until the inner radius is 2.75 times the initial one.

## Results

<img src="data/pressure_stretch.png" width="560">

_Pressure against the stretch of the inner radius. The plot has one of each two steps of `load_control`_

<img src="data/deformed_shapes.png" width="750">

_Undeformed sphere, close to the maximum pressure, and close to the end of `arc_length`, with the same scale_

| Variant | Steps | Largest stretch | Largest pressure [kPa] | Error of the pressure | Iterations per step |
|---|---|---|---|---|---|
| `load_control` | 20 | 1.341 | 73.00 | 0.18% to 0.28% | 3 to 6 |
| `arc_length` | 26 | 2.773 | 75.12 | 0.07% to 0.28% | 3 to 5 |

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if the error of the pressure in any step, or of its maximum, is larger than 0.5%. `generate_mesh.py` writes the meshes again.

## References

[1] R.W. Ogden. _Non-linear Elastic Deformations_. Dover Publications, 1997.
