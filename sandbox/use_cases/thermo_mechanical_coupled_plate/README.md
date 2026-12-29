# Quadratic (Q2) Coupled Thermo-Mechanical Plate

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Sequential two-stage multiphysics coupling on a unit square discretized with **quadratic `Quadrilateral2D9` elements** ($10 \times 10$, 441 nodes) and **`Line2D3` exterior facet conditions**:

1. **Nonlinear steady heat transfer**: temperature-dependent conductivity $k(T) = k_0 \left(1 + 0.002(T - T_{\text{ref}})\right)$, fixed reference temperature $T = 300\,\text{K}$ on $x = 0$, localized Gaussian Neumann heat flux on $y = 0$ (`ds(1)`), and Robin convective cooling $h(T - T_{\text{ref}})$ on $x = 1$ and $y = 1$ (`ds(2)`).
2. **2D plane-strain thermo-elasticity**: reads the solved nodal `TEMPERATURE` field directly as a UFL `Coefficient` and solves for `DISPLACEMENT` with thermal strain $\boldsymbol{\varepsilon}_{\text{th}} = \alpha_{\text{th}}(T - T_{\text{ref}})\mathbf{I}$ ($E = 200\times 10^3$, $\nu = 0.3$, $\alpha_{\text{th}} = 1.2\times 10^{-5}$), clamped on $x = 0$.

## Results

- Thermal field: $T_{\min} = 300.00\,\text{K}$, $T_{\max} = 321.54\,\text{K}$
- Mechanical thermal expansion: $\max \|\mathbf{u}\| = 1.5786 \times 10^{-4}$

<p align="center">
  <img src="data/thermo_mechanical_q2_results.png" alt="Q2 nonlinear temperature field and exaggerated thermal expansion" style="width: 720px;"/>
</p>
