# 4th-Order Nonlinear Cahn–Hilliard Spinodal Decomposition

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Spinodal phase separation governed by the 4th-order nonlinear Cahn–Hilliard equation with double-well free energy $f(c) = \frac{1}{4}(c^2 - 1)^2$, split into an **equal-order mixed Q1–Q1** two-field system on a $24 \times 24$ `Quadrilateral2D4` mesh:

$$\frac{\partial c}{\partial t} - M \Delta \mu = 0, \qquad \mu - (c^3 - c) + \varepsilon^2 \Delta c = 0$$

with interface parameter $\varepsilon = 0.035$, mobility $M = 1.0$, homogeneous Neumann boundary conditions, and Crank–Nicolson ($\theta = 0.5$) time stepping over 60 steps ($\Delta t = 5\times 10^{-4}$). Concentration $c$ and chemical potential $\mu$ are mapped to `(TEMPERATURE, PRESSURE)` with `u_n` read from Kratos buffer step `1`.

## Results

Starting from uniform random fluctuations $c_0 \in [-0.08, +0.08]$, the mixture undergoes spinodal decomposition into saturated $\pm 1$ phase domains:

| Step | Time $t$ | $\min(c)$ | $\max(c)$ |
| :---: | :---: | ---: | ---: |
| 0 | $0.0000$ | $-0.079$ | $+0.080$ |
| 20 | $0.0100$ | $-0.235$ | $+0.189$ |
| 60 | $0.0300$ | $-0.981$ | $+1.004$ |

<p align="center">
  <img src="data/cahn_hilliard_spinodal.png" alt="Cahn-Hilliard spinodal decomposition evolution" style="width: 760px;"/>
</p>
