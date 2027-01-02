# Pure-BSD Stabilized ASGS Navier–Stokes Cavity with Batched Assembly & Field-Split Schur GMRES

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Solves an equal-order P1–P1 (`Triangle2D3`) incompressible lid-driven cavity using:
- Kratos-consistent ASGS/PSPG/SUPG/grad-div stabilization (`stabilization.navier_stokes_asgs`),
- SIMD batched assembly via `SandboxBlockBuilderAndSolver` (`use_batched_builder=True`),
- Disjoint per-subspace `EquationId` export (`form.get_field_split_indices`) for `velocity` and `pressure` blocks,
- Right-preconditioned Schur-complement GMRES (`solve_schur_preconditioned_gmres`) and ready-to-use `TrilinosApplication` `block_schur` solver JSON generation.

## Verified Results

- `id_source = equation_id`, `total_dofs = 243` (`velocity_free = 98`, `pressure_free = 80`)
- Schur-preconditioned GMRES: `converged = True`, `16` iterations, relative residual `3.24e-13`.
