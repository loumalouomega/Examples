# 3D Large-Deformation Compressible Neo-Hookean Cantilever Beam

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

A slender 3D cantilever beam of dimensions $4.0 \times 0.4 \times 0.4$ is discretized with `Hexahedra3D8` elements ($12 \times 2 \times 2$) and clamped at $x = 0$. A downward dead-load shear traction $t_y = -120$ is applied on the free tip $x = 4.0$ via `SandboxCondition3D4N` (`ds(1)`), ramped over 8 incremental load steps.

The compressible Total Lagrangian neo-Hookean strain energy density is defined directly in UFL and differentiated automatically to obtain both the residual and consistent tangent:

$$\psi(\mathbf{F}) = \frac{\mu}{2}\left(\mathrm{tr}(\mathbf{F}^T\mathbf{F}) - 3\right) - \mu \ln J + \frac{\lambda}{2}(\ln J)^2, \qquad \mathbf{F} = \mathbf{I} + \nabla \mathbf{u}, \quad J = \det \mathbf{F}$$

with $E = 10^5$ and $\nu = 0.3$.

## Results

| Step | Total Load $F$ | Tip $u_x$ | Tip $u_y$ (Neo-Hookean 3D) | Tip $u_y$ (Linear Euler–Bernoulli) |
| :---: | ---: | ---: | ---: | ---: |
| 1 | $-2.400$ | $-0.004906$ | $-0.181644$ | $-0.240000$ |
| 4 | $-9.600$ | $-0.074617$ | $-0.704980$ | $-0.960000$ |
| 8 | $-19.200$ | $-0.259629$ | $-1.297909$ | $-1.920000$ |

The finite-strain model captures both axial shortening ($u_x = -0.2596$) and geometric stiffening at deflections exceeding 30% of the beam length.

<p align="center">
  <img src="data/cantilever_3d_results.png" alt="3D Neo-Hookean cantilever load-deflection and deformed centerline" style="width: 720px;"/>
</p>
