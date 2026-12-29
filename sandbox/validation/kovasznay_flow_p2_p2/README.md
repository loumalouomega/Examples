# Quadratic P2–P2 (`Triangle2D6`) Stabilised Kovasznay Flow

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Steady 2D incompressible Navier–Stokes flow at $\mathrm{Re} = 40$ on $[-0.5, 1.0] \times [-0.5, 1.5]$ compared against the exact analytical solution of **Kovasznay (1948)**:

$$u_x = 1 - e^{\lambda x}\cos(2\pi y), \quad u_y = \frac{\lambda}{2\pi}e^{\lambda x}\sin(2\pi y), \quad p = \frac{1}{2}(1 - e^{2\lambda x}), \quad \lambda = \frac{\mathrm{Re}}{2} - \sqrt{\frac{\mathrm{Re}^2}{4} + 4\pi^2}$$

The formulation uses **quadratic `Triangle2D6` elements** with an equal-order mixed **P2–P2** `(VELOCITY, PRESSURE)` space, full strong momentum residual $\mathbf{r}_m = (\mathbf{u}\cdot\nabla)\mathbf{u} + \nabla p - \nu \Delta\mathbf{u}$ (including the non-vanishing P2 viscous Laplacian), and SUPG/PSPG stabilization with $h = \sqrt{|\det J|}$.

## Results

| Mesh $N \times N$ | Nodes | Relative $L^2(\mathbf{u})$ Error | Relative $L^2(p)$ Error |
| :---: | :---: | ---: | ---: |
| $6 \times 6$ | 169 | $1.3538 \times 10^{-2}$ | $1.1320 \times 10^{-1}$ |
| $12 \times 12$ | 625 | $1.9719 \times 10^{-3}$ | $1.5211 \times 10^{-2}$ |
| **Observed order** | — | **$2.78$** | **$2.90$** |

<p align="center">
  <img src="data/kovasznay_p2_results.png" alt="Kovasznay flow Re=40 velocity field and pointwise error on Triangle2D6" style="width: 720px;"/>
</p>
