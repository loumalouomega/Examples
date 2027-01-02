# HPC Read-Only AOT Workflow & 3D Neo-Hookean Live GPU Runtime CSR Assembly (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Combines the production HPC ahead-of-time (AOT) deployment pipeline with 3D finite-strain nonlinear live GPU runtime CSR assembly:

1. **HPC Login-Node Pre-Compilation & Read-Only Compute-Node Execution**: compiles on a login cache, exports a portable JSON manifest (`export_aot_manifest`), relocates the cache to a `0500` read-only directory, verifies SHA-256 digests (`verify_aot_manifest`), and solves a 2D `Quadrilateral2D4` PDE with `KRATOS_SANDBOX_AOT_ONLY=1` and `KRATOS_SANDBOX_CC=/nonexistent_hpc_compiler` (plus runs a `benchmark_runner` snapshot).
2. **3D Large-Strain Total Lagrangian Neo-Hookean Cantilever (`Hexahedra3D8`)**: compiles a live Kokkos GPU runtime CSR assembler (`form.compile_gpu_runtime(backend="kokkos")`) and solves the full nonlinear 3D finite-strain beam (`nnz = 7056`, tip deflection $u_z = -0.3345$) via `SandboxGPURuntime.solve_newton(...)`, matching Kratos CPU Newton–Raphson to machine precision.

## Verified Results

| Benchmark | Key Metrics | Max Error |
| :--- | :--- | :---: |
| HPC Read-Only `0500` AOT Solve (no compiler) | `1` verified kernel, `cache_hit = True`, warm hit `2.6 ms` | `4.441e-16` |
| 3D Neo-Hookean `Hexahedra3D8` Live Kokkos CSR | `nnz = 7056`, `6` Newton iters, tip $u_z = -0.3345$ | `2.776e-16` vs CPU |

![3D Neo-Hookean Live Kokkos CSR Beam & Convergence](data/hpc_aot_and_3d_hyperelastic_gpu.png)

## How to Run

```sh
python3 source/MainKratos.py
```
