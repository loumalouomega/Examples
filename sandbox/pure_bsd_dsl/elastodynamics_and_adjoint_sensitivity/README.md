# Pure-BSD Elastodynamics (Bossak / `Kratos::Future`) & Automatic Discrete Adjoint Sensitivities

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Showcases two advanced pure-BSD workflows on `Quadrilateral2D4`:
1. **Elastodynamics with separate Mass & Damping kernels**: passes `mass_form` and `damping_form` into `SandboxForm` and integrates 5 dynamic steps with Kratos's `ResidualBasedBossakDisplacementScheme` (full `CalculateMassMatrix` / `CalculateDampingMatrix` / `Kratos::Future::BDFScheme` contract).
2. **Discrete Adjoint Parameter & Shape Sensitivities**: solves a 2D elastic plate compliance problem and computes exact total parameter gradients ($\mathrm{d}C/\mathrm{d}E$) and nodal `SHAPE_SENSITIVITY` vectors ($\mathrm{d}C/\mathrm{d}\mathbf{X}$) via `SandboxAdjointSensitivity` (`CalculateFirstDerivativesLHS` + `CalculateSensitivityMatrix`).

## Verified Results

- Bossak elastodynamics (5 steps, $\Delta t = 0.01$): `max tip u_x = 3.146267e-04`
- Adjoint compliance sensitivity: `C = 6.891925e-02`, `dC/dE = -6.891925e-06` vs exact `-C/E` (relative error `6.15e-16`), `max|dC/dX| = 5.3776e-02`.
