# 3D Immersed Curved Sphere Cut-FEM & 3D Bi-Material Non-Matching Mortar Elasticity (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Demonstrates curved 3D unfitted Cut-FEM convergence and heterogeneous 3D non-matching Mortar elasticity coupling:

1. **3D Immersed Curved Sphere Cut-FEM (`apply_level_set_cut_quadrature_3d`)**: solves $-\Delta u = 6$ inside the spherical domain $\phi(x,y,z) = \|\mathbf{x} - (0.5,0.5,0.5)\| - 0.42 \le 0$ with immersed Nitsche $u = 0$ on $\partial\Omega$ (`Tetrahedra3D4` background grids $4^3, 6^3, 8^3$).
2. **3D Bi-Material Non-Matching Mortar Elasticity (`link_non_matching_interface_3d`)**: couples a coarse `2×2×2` soft left block ($E_L = 10^4$) to a non-matching `2×3×3` stiff right block ($E_R = 4\times 10^4$, $\nu = 0$) across $x = 0.5$ using spatially varying non-historical nodal `YOUNG_MODULUS` on `dS` (`Hexahedra3D8`). Recovers the exact piecewise-linear analytical displacement ($u_x(0.5) = 0.0800$) and continuous interface traction to machine precision.

## Verified Results

| Benchmark | Mesh / Discretization | Observed Error / Rate |
| :--- | :--- | :--- |
| 3D Immersed Sphere Cut-FEM ($n=4$) | `Tetrahedra3D4` | Interior RMS `4.643e-03` |
| 3D Immersed Sphere Cut-FEM ($n=6$) | `Tetrahedra3D4` | Interior RMS `1.126e-03` (rate `3.50`) |
| 3D Immersed Sphere Cut-FEM ($n=8$) | `Tetrahedra3D4` | Interior RMS `6.837e-04` (rate `1.73`) |
| 3D Bi-Material Non-Matching Mortar ($E_R/E_L = 4$) | `2×2×2` vs `2×3×3` `Hexahedra3D8` (`16` pairs) | Max err `4.163e-16` ($u_x(0.5) = 0.0800$) |

![3D Immersed Sphere Cut-FEM & Bi-Material Non-Matching Mortar](data/cutfem_sphere_and_bimaterial_mortar_3d.png)

## How to Run

```sh
python3 source/MainKratos.py
```
