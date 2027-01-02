# 3D Curved Surface Manifold PDE: Laplace–Beltrami on a Half-Cylinder (`Quadrilateral3D9`)

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Solves the intrinsic surface Laplace–Beltrami equation on a curved 3D unit half-cylinder $\Gamma = \{(\cos\theta, \sin\theta, z) : \theta \in [0, \pi],\, z \in [0, 1]\} \subset \mathbb{R}^3$ using curved quadratic `Quadrilateral3D9` (`SandboxElementQuad3D9N`) manifold elements and `Line3D3` (`SandboxConditionLine3D3N`) co-normal Neumann boundary conditions (`ds(1)`):

$$-\Delta_\Gamma u + u = 2 y z^2 \quad \text{on } \Gamma, \qquad \frac{\partial u}{\partial n_\Gamma}\Big|_{z=1} = 2 y \quad (\text{`ds(1)`}), \qquad \frac{\partial u}{\partial n_\Gamma}\Big|_{z=0} = 0, \qquad u|_{\theta=0,\pi} = 0$$

`native_backend.py` automatically computes the first fundamental form $\mathbf{g} = \mathbf{J}^T \mathbf{J}$, surface measure $d\Gamma = \sqrt{\det\mathbf{g}}\,d\hat{\Omega}$, and tangential surface gradients $\nabla_\Gamma u = \mathbf{J}\mathbf{g}^{-1}\hat{\nabla}u$. The exact solution is $u(\theta, z) = \sin(\theta)(1 + z^2) = y(1 + z^2)$.

## Verified Results

| Curved `Quadrilateral3D9` Mesh | Elements | $\max |u_h - u_{\mathrm{exact}}|$ | Observed Rate |
| :---: | :---: | ---: | :---: |
| `4×4` | 16 | `1.161e-03` | — |
| `8×8` | 64 | `8.011e-05` | `3.86` |
| `16×16` | 256 | `5.170e-06` | `3.95` |

<p align="center">
  <img src="data/surface_laplace_beltrami_3d.png" alt="3D curved cylinder Laplace-Beltrami solution and convergence" style="width: 720px;"/>
</p>
