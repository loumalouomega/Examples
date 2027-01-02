# 3D Cut-FEM (Marching Tetrahedra) & 3D Non-Matching Surface Mortar (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Demonstrates the Section 10.2 3D unfitted and non-matching interface capabilities of `SandboxApplication.immersed_mortar`:

1. **3D Marching-Tetrahedra Cut-FEM (`apply_level_set_cut_quadrature_3d`)**: clips a 3D background cube mesh (`Tetrahedra3D4` and 6-tet Kuhn-decomposed `Hexahedra3D8`) against an oblique level-set plane $\phi(x,y,z) = x + 0.25y + 0.2z - 0.72 \le 0$, attaches exact sub-tetrahedral volume quadrature and triangulated `SandboxCondition3D3N` immersed Nitsche boundary conditions (`ds(1)`), and recovers an exact 3D linear field to machine precision.
2. **3D Non-Matching Surface Mortar / Nitsche (`link_non_matching_interface_3d`)**: couples a coarse `2×2×2` left cube $[0, 0.5]\times [0,1]^2$ to a non-matching `3×3×3` right cube $[0.5, 1]\times [0,1]^2$ across $x = 0.5$ using exact 2D Sutherland–Hodgman convex polygon clipping, fan triangulation, and 3D Newton inverse isoparametric mapping on both `Hexahedra3D8` and `Tetrahedra3D4`.

## Verified Results

| Benchmark | Geometry | Cut/Interface Stats | Max Nodal Error |
| :--- | :--- | :--- | :---: |
| 3D Tilted-Plane Cut-FEM | `Tetrahedra3D4` | `48` in / `66` cut / `48` out | `1.332e-15` |
| 3D Tilted-Plane Cut-FEM | `Hexahedra3D8` | `8` in / `11` cut / `8` out | `5.769e-13` |
| 3D Non-Matching Mortar (`2×2×2` vs `3×3×3`) | `Hexahedra3D8` | `16` clipped face pairs | `2.665e-15` |
| 3D Non-Matching Mortar (`2×2×2` vs `3×3×3`) | `Tetrahedra3D4` | `36` clipped face pairs | `8.882e-15` |

![3D Cut-FEM & 3D Non-Matching Surface Mortar](data/cutfem_mortar_3d.png)

## How to Run

```sh
python3 source/MainKratos.py
```
