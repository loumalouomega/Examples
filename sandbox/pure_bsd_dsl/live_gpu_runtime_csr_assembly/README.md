# Live GPU / Kokkos / SYCL / OpenMP-Target Runtime CSR Assembly (Pure-BSD)

**Author:** SandboxApplication contributors
**Kratos version:** 10.4 (`SandboxApplication`, 100% BSD-3-Clause — zero FEniCSx dependencies)

## Problem Description

Demonstrates the Section 10.3 live GPU-portable runtime assembly pipeline (`form.compile_gpu_runtime(...)` / `SandboxGPURuntime`):

1. **2D `Quadrilateral2D4` Linear Elasticity** (`8×8` mesh, `nnz = 2500`): compiles and loads cached shared-library drivers for **all three GPU backends** (`kokkos`, `sycl`, `openmp_target`), runs fused parallel element evaluation + atomic CSR matrix/RHS scatter (`sandbox_gpu_assemble_csr`), solves the global system, and matches Kratos CPU `ResidualBasedNewtonRaphsonStrategy` to machine precision.
2. **3D `Tetrahedra3D4` Nonlinear Diffusion** ($(1 + u^2)\nabla u \cdot \nabla v$, `384` elements, `nnz = 1333`): runs full nonlinear Newton iteration using `SandboxGPURuntime.solve_newton(...)`, achieving quadratic convergence in 5 iterations and matching Kratos CPU to machine precision.

When real device toolchains are installed, set `KRATOS_SANDBOX_GPU_CXX` and `KRATOS_SANDBOX_GPU_FLAGS` (e.g. `-DSANDBOX_ENABLE_KOKKOS`, `-fsycl -DSANDBOX_ENABLE_SYCL`, or `-fopenmp -foffload=... -DSANDBOX_ENABLE_OMP_TARGET`); otherwise it compiles cleanly with C++20 + OpenMP multi-threaded host execution.

## Verified Results

| Problem | Backend | Matrix NNZ | Newton Iters | Max Error vs Kratos CPU |
| :--- | :--- | :---: | :---: | :---: |
| 2D Q4 Linear Elasticity | `kokkos` | `2500` | 2 | `1.180e-16` |
| 2D Q4 Linear Elasticity | `sycl` | `2500` | 2 | `1.180e-16` |
| 2D Q4 Linear Elasticity | `openmp_target` | `2500` | 2 | `1.180e-16` |
| 3D Tet4 Nonlinear Diffusion (`384` elems) | `openmp_target` | `1333` | 5 (`res = 2.09e-16`) | `5.551e-17` |

![Live GPU Runtime CSR Elasticity & 3D Nonlinear Newton](data/gpu_runtime_csr.png)

## How to Run

```sh
python3 source/MainKratos.py
```
