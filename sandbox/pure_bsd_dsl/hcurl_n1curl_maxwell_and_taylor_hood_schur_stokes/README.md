# H(curl) N1curl Maxwell Curl–Curl & Mixed-Order Taylor–Hood P2–P1 Schur-GMRES Stokes (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Showcases edge-element covariant Piola spaces and inf-sup stable mixed-order block preconditioners in pure BSD-3-Clause Python:

1. **2D $H(\mathrm{curl})$ `N1curl` Maxwell Curl–Curl Problem** ($\nabla\times(\nabla\times \mathbf{E}) + \mathbf{E} = \mathbf{f}$ on `Triangle2D6` with automatic mixed-orientation edge `SetDofTransform`): reconstructs the exact rotational field $\mathbf{E}(x,y) = (2 - 0.5y, 3 + 0.5x)$ via covariant Piola pullback $\mathbf{J}^{-T}\hat{\boldsymbol{\psi}}$ across `85` edge DOFs.
2. **Mixed-Order Taylor–Hood `P2–P1` (`Triangle2D6`) Lid-Driven Cavity Stokes**: extracts exact disjoint velocity/pressure `EquationId` blocks via `form.get_field_split_indices`, confirms the exact zero pressure–pressure saddle-point block (`C.nnz == 0`), and solves with right-preconditioned Schur-complement GMRES (`solve_schur_preconditioned_gmres`), matching monolithic `LinearSolversApplication.SparseLUSolver`.

## Verified Results

| Benchmark | Discretization | Metrics | Error / Agreement |
| :--- | :--- | :--- | :---: |
| 2D $H(\mathrm{curl})$ `N1curl` Maxwell | `5×5` `Triangle2D6` (`85` edge DOFs) | `needs_dof_transform = True` | `1.412e-13` |
| Taylor–Hood `P2–P1` Stokes Cavity | `5×5` `Triangle2D6` (`242` $u$ / `36` $p$ DOFs) | `C.nnz = 0`, `28` Schur GMRES iters | `2.911e-10` vs LU |

![H(curl) N1curl Maxwell & Taylor-Hood P2-P1 Schur-GMRES Stokes](data/n1curl_maxwell_and_taylor_hood_stokes.png)

## How to Run

```sh
python3 source/MainKratos.py
```
