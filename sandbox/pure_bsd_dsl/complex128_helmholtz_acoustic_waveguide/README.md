# Complex-Valued (`complex128`) 2D Helmholtz Acoustic Waveguide with Sommerfeld Absorbing BC

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Frequency-domain complex Helmholtz acoustic waveguide on $[0, 2] \times [0, 0.5]$ using quadratic `Triangle2D6` (`SandboxElement2D6N`) elements with pure-BSD `scalar_type="complex128"` (real/imaginary split C99 codegen without `<complex.h>`, mapped to Kratos's real $2 \times 2$ block system using `(TEMPERATURE, PRESSURE)` for $(\mathrm{Re}(p), \mathrm{Im}(p))$):

$$-\Delta p - k^2 p = 0 \quad \text{in } \Omega, \qquad p(0, y) = 1 + 0i, \qquad \frac{\partial p}{\partial n} - i k p = 0 \quad \text{on } x = 2 \text{ (`ds(1)` Sommerfeld ABC)}$$

with sound-hard Neumann walls ($\partial_n p = 0$) on $y = 0, 0.5$. The exact traveling-wave solution is $p(x, y) = e^{i k x} = \cos(kx) + i\sin(kx)$ with uniform envelope $|p| \equiv 1$ (zero spurious reflection).

## Verified Results (`18×4` Quadratic `Triangle2D6` Mesh)

| Wavenumber $k$ | Relative $L^2$ Error | Envelope Error $\max\big||p_h| - 1\big|$ |
| :---: | ---: | ---: |
| $\pi$ | `1.082e-04` | `3.516e-05` |
| $2\pi$ | `1.383e-03` | `5.295e-04` |
| $3\pi$ | `9.188e-03` | `3.488e-03` |

<p align="center">
  <img src="data/helmholtz_complex128.png" alt="Complex128 Helmholtz acoustic waveguide solution" style="width: 720px;"/>
</p>
