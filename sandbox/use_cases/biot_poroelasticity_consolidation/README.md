# Monolithic Biot Poroelasticity: Terzaghi 1D Consolidation

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Fully coupled **monolithic Biot poroelasticity** solving simultaneously for solid displacement $\mathbf{u}$ and pore pressure $p$ on a `Triangle2D3` mesh (`(DISPLACEMENT, PRESSURE)` mixed space):

$$\nabla \cdot \left(\boldsymbol{\sigma}_{\text{eff}}(\mathbf{u}) - \alpha p \mathbf{I}\right) = \mathbf{0}, \qquad \alpha \frac{\partial (\nabla \cdot \mathbf{u})}{\partial t} - \frac{k}{\mu_f}\Delta p = 0$$

A compressive surface traction $q_0 = 100$ is applied on the drained top surface $y = H$ ($p = 0$) via `SandboxCondition2D2N` (`ds(1)`), with roller walls ($u_x = 0$), fixed impermeable base ($u_y = 0$), $E = 10^4$, $\nu = 0.2$, $\alpha = 1.0$, and $k/\mu_f = 10^{-4}$.

## Results

Comparison of numerical pore-pressure profiles against Terzaghi's exact analytical series across dimensionless consolidation times $T_v = c_v t / H^2$:

| $T_v$ | Base $p_{\text{num}}$ | Base $p_{\text{exact}}$ | Relative $L^2$ Error |
| :---: | ---: | ---: | ---: |
| 0.05 | 98.56 | 99.69 | $4.07 \times 10^{-2}$ |
| 0.20 | 77.71 | 77.23 | $1.75 \times 10^{-2}$ |
| 0.50 | 38.45 | 37.08 | $3.71 \times 10^{-2}$ |
| 1.00 | 11.60 | 10.80 | $7.44 \times 10^{-2}$ |

<p align="center">
  <img src="data/biot_terzaghi_consolidation.png" alt="Monolithic Biot poroelasticity vs Terzaghi analytical pore pressure" style="width: 600px;"/>
</p>
