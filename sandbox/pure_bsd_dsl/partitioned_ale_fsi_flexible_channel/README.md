# Strongly Coupled 2D Partitioned ALE-FSI (Aitken Relaxation & `CoSimulationApplication` Schema)

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Strongly coupled 2D Fluid–Structure Interaction in a flexible channel $[0, 1]^2$ written entirely in pure-BSD `dsl` + `ale_fsi.py`:
- **Fluid**: stabilized ALE ASGS Navier–Stokes (`ale_navier_stokes_form`, `use_current_coordinates=True`, `Triangle2D3`, $\rho = 1.0$, $\mu = 0.1$) with ramped parabolic inflow and zero-pressure outlet.
- **Mesh Motion**: harmonic ALE mesh solver (`ale_mesh_motion_form`) + BDF1 ALE mesh velocity (`update_ale_mesh_kinematics`) with kinematic no-slip matching $\mathbf{u} = \mathbf{w}_m$ on the moving top wall.
- **Structure**: flexible 1D tensioned elastic membrane along $y = 1$ (`Line2D2`, `SandboxElementLine2D2N`, $T = 2.0$, $k = 10.0$) driven by fluid interface pressure $p_f$.
- **Coupling**: Dirichlet–Neumann `PartitionedFSICoupler` with Aitken dynamic under-relaxation (`tol = 1e-9`) and `generate_cosimulation_parameters` matching Kratos's `CoSimulationApplication` JSON schema.

## Verified Results ($\Delta t = 0.05$)

| Time Step | $t$ | Aitken Iterations | Final Interface Residual | $\max |d_y|$ | $\max |p|$ |
| :---: | :---: | :---: | ---: | ---: | ---: |
| 1 | `0.05` | 21 | `3.85e-10` | `1.7101e-02` | `1.5037` |
| 2 | `0.10` | 22 | `7.44e-10` | `4.3061e-02` | `3.1404` |
| 3 | `0.15` | 24 | `6.37e-10` | `6.1846e-02` | `2.2147` |
| 4 | `0.20` | 21 | `3.16e-10` | `7.2160e-02` | `2.1253` |

<p align="center">
  <img src="data/ale_fsi_convergence.png" alt="Partitioned ALE-FSI Aitken convergence and deformed fluid mesh" style="width: 720px;"/>
</p>
