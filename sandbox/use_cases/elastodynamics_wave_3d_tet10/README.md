# 3D Quadratic (`Tetrahedra3D10`) Transient Elastodynamics Wave Propagation

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Transient 3D elastic P-wave propagation along a bar $[0, 4.0] \times [0, 0.5] \times [0, 0.5]$ discretized with **quadratic 10-node tetrahedra (`Tetrahedra3D10`)** and **6-node triangular boundary facets (`Triangle3D6`)**:

$$\rho \frac{\mathbf{u}^{n+1} - 2\mathbf{u}^n + \mathbf{u}^{n-1}}{\Delta t^2} - \nabla \cdot \boldsymbol{\sigma}(\mathbf{u}^{n+1}) = \mathbf{0}$$

with $E = 100$, $\nu = 0.25$, $\rho = 1.0$ (theoretical P-wave speed $c_p = \sqrt{(\lambda + 2\mu)/\rho} = 10.954$). A smooth Gaussian axial traction impulse peaking at $t_0 = 0.05\,\text{s}$ is applied on $x = 0$ via `ds(1)` using `ProcessInfo[TIME]`, and previous displacement steps are read from Kratos buffer size 3 (`(DISPLACEMENT, 1)` and `(DISPLACEMENT, 2)`).

## Results

| Time $t$ [s] | Peak $v_x$ | Observed Front $x_{\text{peak}}$ | Theoretical $c_p (t - t_0)$ |
| :---: | ---: | ---: | ---: |
| 0.10 | 0.04821 | 0.50 | 0.55 |
| 0.16 | 0.03556 | 1.17 | 1.20 |
| 0.22 | 0.02948 | 1.83 | 1.86 |
| 0.28 | 0.02573 | 2.50 | 2.52 |

<p align="center">
  <img src="data/elastodynamics_3d_tet10_wave.png" alt="3D Tetrahedra3D10 elastic P-wave propagation" style="width: 640px;"/>
</p>
