# Transient Rotating-Pulse Advection–Diffusion (SUPG + BDF2)

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

A Gaussian temperature pulse centered at $(0.5, 0.25)$ is advected through one full revolution ($T = 2.0\,\text{s}$, 40 steps, $\Delta t = 0.05\,\text{s}$) by a rigid-body swirling velocity field $\mathbf{b}(x, y) = (-\pi(y - 0.5), \pi(x - 0.5))$ at high Péclet number ($\kappa = 10^{-4}$, $\mathrm{Pe} \sim 10^4$) on a $30 \times 30$ `Triangle2D3` mesh.

The UFL formulation combines:
- **Second-order BDF2 time integration** reading previous buffer steps `(TEMPERATURE, 1)` and `(TEMPERATURE, 2)` with `DELTA_TIME` from `ProcessInfo`,
- **Spatially varying nodal velocity** `VELOCITY` bound as a vector UFL `Coefficient`, and
- **SUPG stabilization** ($\tau_{\text{SUPG}}$ from `ufl.CellDiameter(mesh)`, $\|\mathbf{b}\|$, $\kappa$, and $\Delta t$) to suppress high-Péclet spurious oscillations.

## Results

| Step | Time $t$ [s] | $T_{\min}$ | $T_{\max}$ |
| :---: | :---: | ---: | ---: |
| 0 | 0.00 | $0.0000$ | $1.0000$ |
| 10 | 0.50 | $-0.0607$ | $0.6815$ |
| 20 | 1.00 | $-0.0993$ | $0.5551$ |
| 40 | 2.00 | $-0.1157$ | $0.4333$ |

<p align="center">
  <img src="data/rotating_pulse_bdf2_supg.png" alt="SUPG + BDF2 rotating Gaussian pulse snapshots" style="width: 760px;"/>
</p>
