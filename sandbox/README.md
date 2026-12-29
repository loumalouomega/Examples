# SandboxApplication Examples

Complex multiphysics, nonlinear, high-order, and transient examples powered by **Kratos Multiphysics `SandboxApplication`** (runtime UFL/FFCx/Basix JIT element and condition generation — no C++ recompilation required).

## Validation Benchmarks

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [3D Large-Deformation Neo-Hookean Cantilever](validation/neohookean_3d_cantilever_bending/README.md) | `Hexahedra3D8` + `Quadrilateral3D4` | Total Lagrangian hyperelasticity, `ufl.derivative`, tagged `ds(1)` tip traction, incremental load stepping |
| [2D Navier-Stokes Lid-Driven Cavity (Re = 100, 400)](validation/navier_stokes_lid_driven_cavity_re400/README.md) | `Triangle2D3` (P1–P1 mixed) | Equal-order mixed `(VELOCITY, PRESSURE)`, SUPG + PSPG stabilization, Re continuation vs Ghia et al. (1982) |

## Use Cases

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [Q2 Coupled Thermo-Mechanical Plate](use_cases/thermo_mechanical_coupled_plate/README.md) | `Quadrilateral2D9` + `Line2D3` | Quadratic Q2 elements, nonlinear $k(T)$ conductivity, Neumann heating `ds(1)` + Robin cooling `ds(2)`, thermal expansion coupling |
| [Transient Rotating-Pulse Advection-Diffusion (SUPG + BDF2)](use_cases/transient_advection_diffusion_supg_bdf2/README.md) | `Triangle2D3` | High-Péclet ($\mathrm{Pe} \sim 10^4$) swirling flow, SUPG stabilization, BDF2 buffer steps `(TEMPERATURE, 1)` & `(TEMPERATURE, 2)`, `ProcessInfo[DELTA_TIME]` |

## Running Any Example

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0 matplotlib
python3 <example_folder>/source/MainKratos.py
```
