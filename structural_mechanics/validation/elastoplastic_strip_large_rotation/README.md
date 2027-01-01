# Elastoplastic Strip with Large Rotations (Updated and Total Lagrangian)

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`, `ConstitutiveLawsApplication`

**Source files:** [Elastoplastic Strip with Large Rotations (Updated and Total Lagrangian)](source)

## Case specification

A cantilever strip in plane strain is bent by a pressure on its upper side, far beyond yielding. The pressure follows the surface. It goes up to 0.5 MPa, is removed, goes to -0.5 MPa, and is removed again. The free end rotates up to 43 degrees.

| | |
|---|---|
| Length, thickness | 100, 4 mm |
| Young's modulus | 70000 MPa |
| Poisson's ratio | 0.3 |
| Yield stress | 200 MPa |
| Isotropic hardening modulus | 7000 MPa |

| Variant | Element | Constitutive law |
|---|---|---|
| `2d_total_lagrangian` | `TotalLagrangianElement2D8N` | `SmallStrainJ2PlasticityPlaneStrain2DLaw` |
| `2d_updated_lagrangian` | `UpdatedLagrangianElement2D8N` | `SmallStrainJ2PlasticityPlaneStrain2DLaw` |
| `3d_updated_lagrangian` | `UpdatedLagrangianElement3D20N` | `SmallStrainJ2Plasticity3DLaw` |
| `3d_isotropic_kinematic_law` | `UpdatedLagrangianElement3D20N` | `PlasticityIsotropicKinematicJ2Law` |

All the meshes have 25 x 2 quadratic elements. The 3D ones have one element across the width, without displacement in that direction.

The laws relate the Green-Lagrange strain and the second Piola-Kirchhoff stress, so **the four variants are the same problem** and must give the same results. It tests:

- The stress and the stiffness of the Updated Lagrangian elements with small strain laws.
- The three J2 laws when the element does not provide the strain. `PlasticityIsotropicKinematicJ2Law` is used only with isotropic hardening.
- The pressure stiffness of `LineLoadCondition2D3N` and `SurfaceLoadCondition3D8N`.
- `STRAIN_ENERGY` of the J2 laws.

## Results

<img src="data/deformed_shapes.png" width="560">

_Deformed shapes of `2d_total_lagrangian`, without enlarging the displacements_

<img src="data/load_cycle.png" width="850">

_Left: pressure against the displacement of the tip. Right: energy balance of `2d_total_lagrangian`. The pressure is the largest at the time 1, zero at 2, the smallest at 3, and zero at 4_

| Variant | Tip at 0.5 MPa (x, y) [mm] | Tip at the end (x, y) [mm] | Iterations in the 80 steps |
|---|---|---|---|
| `2d_total_lagrangian` | -19.0558, -57.8744 | -7.1212, -37.6033 | 388 |
| `2d_updated_lagrangian` | -19.0558, -57.8744 | -7.1212, -37.6033 | 394 |
| `3d_updated_lagrangian` | -19.0558, -57.8744 | -7.1212, -37.6033 | 414 |
| `3d_isotropic_kinematic_law` | -19.0558, -57.8744 | -7.1212, -37.6033 | 419 |

- The relative differences between the variants are smaller than 10<sup>-7</sup> in the whole cycle.
- The dissipated energy is the work of the pressure minus the energy stored in the material. It is zero before yielding, constant while the strip unloads elastically, and it never decreases. Its final value is 561.5 mJ per mm of width.

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if the displacements, the work or the energy of the variants differ by more than 10<sup>-5</sup>, or if the dissipated energy decreases. `generate_mesh.py` writes the meshes again.

## References

[1] J.C. Simo, T.J.R. Hughes. _Computational Inelasticity_. Springer, 1998.
