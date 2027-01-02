# Non-Standard Finite Element Spaces: Quadratic `DG2` SIPG (`dS`) & $H(\mathrm{div})$ `RT1` Flux Reconstruction

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Showcases two non-CG finite-element formulations running natively in pure-BSD `SandboxApplication.dsl` on `Triangle2D6`:
1. **Quadratic Discontinuous Galerkin (`DG2`) Symmetric Interior Penalty (`dS` SIPG)**: completely unshared per-element nodes (`6` independent nodes per triangle), zero strong Dirichlet fixity (`u_ex = sin(pi x) sin(pi y)` imposed weakly via Nitsche `ds`, interior jumps penalized via `dsl.dS`), verifying optimal $O(h^3)$ convergence.
2. **$H(\mathrm{div})$ Raviart–Thomas (`RT1`) Flux Projection**: edge-DOF contravariant Piola space (`family="RT", degree=1`) on mixed-orientation triangles with automatic `SandboxElement::SetDofTransform` edge orientation signs, reconstructing $\mathbf{q}(\mathbf{x}) = (1.2 + 0.5x,\,-0.4 + 0.5y)$ to machine precision.

## Verified Results

| `DG2` SIPG Mesh | Unshared Nodes | RMS Error | Observed Rate |
| :---: | :---: | ---: | :---: |
| `2×2` | 48 | `2.343e-02` | — |
| `4×4` | 192 | `2.696e-03` | `3.12` |
| `8×8` | 768 | `2.940e-04` | `3.20` |

- **$H(\mathrm{div})$ `RT1` mixed-orientation centroid flux reconstruction**: $\max |\mathbf{q}_h - \mathbf{q}_{\mathrm{exact}}| = \mathbf{9.262 \times 10^{-14}}$.

<p align="center">
  <img src="data/dg2_sipg_and_rt1_darcy.png" alt="DG2 SIPG convergence and H(div) RT1 reconstructed flux" style="width: 720px;"/>
</p>
