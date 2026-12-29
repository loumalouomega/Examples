# SandboxApplication Examples

Complex multiphysics, nonlinear, high-order, and transient examples powered by **Kratos Multiphysics `SandboxApplication`** (runtime UFL/FFCx/Basix JIT element and condition generation — no C++ recompilation required).

## Validation Benchmarks

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [3D Large-Deformation Neo-Hookean Cantilever](validation/neohookean_3d_cantilever_bending/README.md) | `Hexahedra3D8` + `Quadrilateral3D4` | Total Lagrangian hyperelasticity, `ufl.derivative`, tagged `ds(1)` tip traction, incremental load stepping |
| [2D Navier-Stokes Lid-Driven Cavity (Re = 100, 400)](validation/navier_stokes_lid_driven_cavity_re400/README.md) | `Triangle2D3` (P1–P1 mixed) | Equal-order mixed `(VELOCITY, PRESSURE)`, SUPG + PSPG stabilization, Re continuation vs Ghia et al. (1982) |
| [Quadratic P2–P2 Kovasznay Flow (Re = 40)](validation/kovasznay_flow_p2_p2/README.md) | `Triangle2D6` (P2–P2 mixed) | Quadratic mixed Navier–Stokes with viscous Laplacian in strong residual, $O(h^3)$ convergence vs Kovasznay (1948) |

## Use Cases

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [Q2 Coupled Thermo-Mechanical Plate](use_cases/thermo_mechanical_coupled_plate/README.md) | `Quadrilateral2D9` + `Line2D3` | Quadratic Q2 elements, nonlinear $k(T)$ conductivity, Neumann heating `ds(1)` + Robin cooling `ds(2)`, thermal expansion coupling |
| [Transient Rotating-Pulse Advection-Diffusion (SUPG + BDF2)](use_cases/transient_advection_diffusion_supg_bdf2/README.md) | `Triangle2D3` | High-Péclet ($\mathrm{Pe} \sim 10^4$) swirling flow, SUPG stabilization, BDF2 buffer steps `(TEMPERATURE, 1)` & `(TEMPERATURE, 2)`, `ProcessInfo[DELTA_TIME]` |
| [4th-Order Nonlinear Cahn–Hilliard Spinodal Decomposition](use_cases/cahn_hilliard_phase_separation/README.md) | `Quadrilateral2D4` (Q1–Q1 mixed) | 4th-order nonlinear phase-field PDE split into mixed `(c, mu)`, Crank–Nicolson, automatic Newton linearization of cubic potential |
| [Monolithic Biot Poroelasticity (Terzaghi Consolidation)](use_cases/biot_poroelasticity_consolidation/README.md) | `Triangle2D3` + `Line2D2` (mixed) | Fully coupled monolithic `(DISPLACEMENT, PRESSURE)` solid-fluid consolidation, `ds(1)` load, vs exact Terzaghi analytical series |
| [3D Quadratic Elastodynamics P-Wave Propagation](use_cases/elastodynamics_wave_3d_tet10/README.md) | `Tetrahedra3D10` + `Triangle3D6` | Quadratic 3D tets, 2nd-order implicit elastodynamics (buffer size 3), time-varying `ds(1)` Gaussian pulse via `ProcessInfo[TIME]` |

## Running Any Example

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0 matplotlib
python3 <example_folder>/source/MainKratos.py
```
