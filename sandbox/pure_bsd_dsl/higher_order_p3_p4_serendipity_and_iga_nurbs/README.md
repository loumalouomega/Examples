# Higher-Order P3/P4 Lagrange, 3D Serendipity H20 & Exact IGA NURBS (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Demonstrates the Section 10.1 high-order, serendipity, and isogeometric capabilities of `SandboxApplication`:

1. **Exponential $p$-refinement (`P1` through `P4`)** on a fixed `4×4` triangular mesh solving $-\Delta u = 2\pi^2 \sin(\pi x)\sin(\pi y)$ on $[0, 1]^2$ with `Triangle2D3`, `Triangle2D6`, `Triangle2D10` (10-node cubic), and `Triangle2D15` (15-node quartic).
2. **3D 20-node Serendipity (`Hexahedra3D20`, `family="Serendipity"`)**: exact quadratic polynomial recovery on a `2×2×2` cube mesh with 81 nodes (vs 125 for Q27).
3. **Pure-BSD Isogeometric Analysis (IGA NURBS)** (`iga_nurbs.py`): exact rational quadratic ($p=2$) quarter-annulus patch (`make_exact_quarter_annulus_nurbs`) with Boehm knot insertion ($3\times 3 \to 6\times 6 \to 12\times 12$ spans), verifying exact circular arcs and optimal $O(h^3)$ $L^2$ convergence.

## Verified Results

| Discretization | DOFs | Metric | Observed Value |
| :--- | :---: | :--- | :---: |
| `Triangle2D3` (P1) | 25 | Max nodal error | `4.985e-02` |
| `Triangle2D6` (P2) | 81 | Max nodal error | `3.521e-03` |
| `Triangle2D10` (P3) | 169 | Max nodal error | `8.142e-04` |
| `Triangle2D15` (P4) | 289 | Max nodal error | `5.996e-05` |
| `Hexahedra3D20` (H20 Serendipity) | 81 | Quadratic patch error | `2.220e-16` |
| NURBS Quarter-Annulus ($p=2$) | 196 ($12\times 12$ spans) | Arc error / $L^2$ rate | `4.441e-16` / `O(h^3.09)` |

![Higher-Order p-Refinement & Exact NURBS Quarter-Annulus](data/higher_order_and_nurbs.png)

## How to Run

```sh
python3 source/MainKratos.py
```
