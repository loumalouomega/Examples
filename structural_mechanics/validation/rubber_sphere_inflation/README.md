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

It tests the stiffness and the pressure update of the Q1P0 element, and the stiffness of the follower pressure in `SurfaceLoadCondition3D4N`. Without the right stiffness, Newton's method needs many more iterations.

### Closed-form solution

For an incompressible neo-Hookean material with shear modulus μ:

P = 2 μ [1/λ<sub>b</sub> + 1/(4 λ<sub>b</sub><sup>4</sup>) - 1/λ<sub>a</sub> - 1/(4 λ<sub>a</sub><sup>4</sup>)]

λ<sub>a</sub> and λ<sub>b</sub> are the stretches of the inner and outer radius, and λ<sub>b</sub>³ = 1 + (λ<sub>a</sub>³ - 1) (R<sub>a</sub>/R<sub>b</sub>)³. The maximum pressure is 75.05 kPa, for λ<sub>a</sub> = 1.470.

### Two branches

- **Stable branch:** the pressure increases to 73 kPa, 97% of the maximum.
- **Unstable branch:** the first step starts from an inflated sphere (radial displacement without change of volume, λ<sub>a</sub> = 1.6575), which is only the initial guess of Newton's method. Then the pressure **decreases** from 72.75 to 48 kPa, and the inner radius grows up to 2.75 times. The initial guess has to be good: 1.645 and 1.665 do not converge to this branch.

The arc-length strategy is not used because it keeps the load vector of the undeformed structure. That is not right for a pressure that follows a surface that becomes several times larger.

## Results

<img src="data/pressure_stretch.png" width="560">

_Pressure against the stretch of the inner radius. The plot has one of each six steps of the unstable branch_

<img src="data/deformed_shapes.png" width="750">

_Undeformed sphere, end of the stable branch, and end of the unstable branch, with the same scale_

| Branch | Steps | Largest stretch | Error of the pressure | Iterations per step |
|---|---|---|---|---|
| Stable | 20 | 1.341 | 0.18% to 0.28% | 3 to 6 |
| Unstable | 100 | 2.754 | 0.07% to 0.13% | 4, and up to 10 in a few steps |

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if the error of the pressure is larger than 0.5% in any step. `generate_mesh.py` writes the meshes again.

## References

[1] R.W. Ogden. _Non-linear Elastic Deformations_. Dover Publications, 1997.
