# 2D Incompressible Navier–Stokes Lid-Driven Cavity (Re = 100 and Re = 400)

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Steady incompressible Navier–Stokes flow in the unit square $[0, 1]^2$ driven by a unit horizontal lid velocity $u_x(x, 1) = 1$ with no-slip walls and pinned pressure $p(0, 0) = 0$.

The problem is discretized with **equal-order mixed P1–P1** `(VELOCITY, PRESSURE)` elements on a $32 \times 32$ `Triangle2D3` mesh (`2,048` elements) using residual-based **SUPG + PSPG** stabilization written in UFL:

$$\tau = \left[\left(\frac{2\rho\|\mathbf{u}\|}{h}\right)^2 + \left(\frac{4\mu}{h^2}\right)^2\right]^{-1/2}, \qquad \mathbf{r}_m = \rho (\mathbf{u}\cdot\nabla)\mathbf{u} + \nabla p$$

Reynolds-number continuation ($\mathrm{Re} = 10 \to 100 \to 250 \to 400$) is solved with Kratos's `ResidualBasedNewtonRaphsonStrategy`.

## Results

| Reynolds Number | $u_x(0.5, 0.5)$ (Sandbox P1–P1) | $u_x(0.5, 0.5)$ (Ghia et al. 1982) | $\min_y u_x(0.5, y)$ (Sandbox) | $\min_y u_x(0.5, y)$ (Ghia et al. 1982) |
| :---: | ---: | ---: | ---: | ---: |
| 100 | $-0.2026$ | $-0.2058$ | $-0.2064$ | $-0.2109$ |
| 400 | $-0.1323$ | $-0.1148$ | $-0.3095$ | $-0.3273$ |

<p align="center">
  <img src="data/cavity_re400_results.png" alt="Lid-driven cavity centerline velocity vs Ghia et al. 1982 and Re=400 speed contour" style="width: 720px;"/>
</p>
