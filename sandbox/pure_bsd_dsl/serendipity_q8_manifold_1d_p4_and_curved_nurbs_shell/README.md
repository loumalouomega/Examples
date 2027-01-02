# 1D P3/P4 Curves, 2D/3D Serendipity Q8 Manifold & 3D Curved NURBS Shell (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Demonstrates higher-order 1D curves, 2D & 3D serendipity elements, and 3D curved NURBS surface PDEs in pure BSD-3-Clause Python:

1. **1D High-Order Tilted Curves (`Line2D4` P3 & `Line2D5` P4)**: solves $-u''(s) = (\pi/L)^2 \sin(\pi s / L)$ along a tilted 2D line of length $L = 5$ using 3 elements (`10` and `13` DOFs).
2. **2D `Quadrilateral2D8` Serendipity Cantilever Elasticity (`family="Serendipity"`)**: 8-node quadratic serendipity beam with Gauss-point `VON_MISES_STRESS` post-processing.
3. **3D Curved Cylinder Manifold (`Quadrilateral3D8`)**: Laplace–Beltrami PDE on an 8-node serendipity surface embedded in $\mathbb{R}^3$ via the first fundamental form $\mathbf{g} = \mathbf{J}^T\mathbf{J}$.
4. **3D Curved NURBS Saddle Shell (`NURBSPatch2D`, `iga_nurbs.py`)**: hyperbolic paraboloid $z = 0.35(x^2 - y^2)$ embedded in $\mathbb{R}^3$ solved directly in B-spline/NURBS parameter space.

## Verified Results

| Benchmark | Discretization | DOFs / Nodes | Verified Metric |
| :--- | :--- | :---: | :--- |
| 1D Tilted Curve Poisson ($L=5$, 3 elems) | `Line2D4` (P3) | 10 DOFs | Max err `2.433e-04` |
| 1D Tilted Curve Poisson ($L=5$, 3 elems) | `Line2D5` (P4) | 13 DOFs | Max err `1.938e-05` |
| 2D Serendipity Cantilever Elasticity | `Quadrilateral2D8` (Q8) | 138 DOFs | Tip $u_y = -0.094572$, max $\sigma_{\text{vM}} = 1106.81$ |
| 3D Curved Cylinder Laplace–Beltrami | `Quadrilateral3D8` (Q3D8) | 93 nodes | Max err `1.110e-15` |
| 3D Curved NURBS Saddle Shell | `NURBSPatch2D` ($6\times 6$) | 36 ctrl pts | Constant patch err `4.441e-15` |

![2D Q8 Serendipity Cantilever & 3D Curved NURBS Saddle Shell](data/serendipity_and_curved_nurbs_shell.png)

## How to Run

```sh
python3 source/MainKratos.py
```
