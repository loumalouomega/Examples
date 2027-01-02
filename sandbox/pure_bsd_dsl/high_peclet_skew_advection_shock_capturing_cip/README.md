# High-Péclet Skew Advection with Discontinuity Capturing (SUPG, YZβ, Codina Crosswind DC & CIP `dS`)

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Steady advection–diffusion on $[0, 1]^2$ (`18×18` `Triangle2D3` mesh) with $\kappa = 10^{-4}$ and skew advection velocity $\mathbf{a} = (\cos 30^\circ, \sin 30^\circ)$ ($\mathrm{Pe}_h \approx 500$), advecting a discontinuous inflow profile $u(0, y) = 1$ for $y \ge 0.25$ and $0$ elsewhere. Compares four pure-BSD `SandboxApplication.stabilization` formulations:
1. **Unstabilized Galerkin**
2. **SUPG** with covariant metric streamline length (`advection_diffusion_supg(..., use_metric=True)`)
3. **SUPG + YZβ & Codina Crosswind Discontinuity Capturing** (`yzbeta_shock_capturing` + `codina_crosswind_dc` with frozen `dsl.stop_grad` viscosity)
4. **Continuous Interior Penalty (CIP `dS`)** penalizing edge gradient jumps (`cip_gradient_jump * dsl.dS`) on continuous P1 triangles.

## Verified Results

| Method | $\min(u)$ | $\max(u)$ | Overshoot | Undershoot |
| :--- | ---: | ---: | ---: | ---: |
| Unstabilized Galerkin | `-0.0951` | `+1.1659` | `0.1659` | `0.0951` |
| SUPG (Metric Streamline) | `-0.0736` | `+1.0906` | `0.0906` | `0.0736` |
| **SUPG + YZβ & Codina Crosswind DC** | **`+0.0000`** | **`+1.0000`** | **`0.0000`** | **`0.0000`** |
| Continuous Interior Penalty (CIP `dS`) | `-0.1105` | `+1.0511` | `0.0511` | `0.1105` |

<p align="center">
  <img src="data/skew_advection_stabilization.png" alt="High-Péclet skew advection stabilization comparison" style="width: 720px;"/>
</p>
