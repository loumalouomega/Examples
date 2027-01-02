# SandboxApplication Examples

Complex multiphysics, nonlinear, high-order, non-standard FE, and transient examples powered by **Kratos Multiphysics `SandboxApplication`** (runtime variational-form JIT element and condition generation — no C++ recompilation required).

## Pure-BSD Native DSL Demos (17 Demos — Zero FEniCSx Required)

These examples run on the **100% BSD-3-Clause** `SandboxApplication.dsl` + `native_backend` pipeline — only standard `numpy`, `sympy`, and `matplotlib` are needed:

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [ConstitutiveLaw Bridge, VTK Post-Processing & C++/GPU Export](pure_bsd_dsl/constitutive_law_and_cpp_gpu_export/README.md) | `Quadrilateral2D4` | `dsl.constitutive_law` (`LinearElasticPlaneStrain2DLaw`), Gauss-point `VON_MISES_STRESS`, `export_cpp(mode="kernel"\|"sympy_gauss")`, Kokkos GPU `export_gpu_cpp` |
| [Stabilized ASGS Navier–Stokes + Batched Assembly & Schur Field-Split](pure_bsd_dsl/stabilized_navier_stokes_field_split_schur/README.md) | `Triangle2D3` (P1–P1 mixed) | `stabilization.navier_stokes_asgs`, `SandboxBlockBuilderAndSolver`, `get_field_split_indices`, Schur GMRES (`3.24e-13`) & Trilinos `block_schur` JSON |
| [Elastodynamics (Bossak / `Kratos::Future`) & Discrete Adjoint Sensitivities](pure_bsd_dsl/elastodynamics_and_adjoint_sensitivity/README.md) | `Quadrilateral2D4` | Separate `mass_form`/`damping_form`, `ResidualBasedBossakDisplacementScheme`, `SandboxAdjointSensitivity` (`dC/dE` rel err `6.15e-16` & nodal `SHAPE_SENSITIVITY`) |
| [Cut-FEM (Nitsche) & Non-Matching Mortar Coupling](pure_bsd_dsl/cutfem_and_non_matching_mortar/README.md) | `Triangle2D3` & `Quadrilateral2D4` | `allow_custom_quadrature=True`, level-set Cut-FEM clipping (`1.78e-15`), `3×3` vs `5×5` non-matching Q4 Mortar (`2.00e-15`) |
| [Nearly Incompressible Cook's Membrane ($\nu=0.4999$): FIC Q1–Q1 & Q1–P0 (`DG0`)](pure_bsd_dsl/cooks_membrane_nearly_incompressible_fic_q1p0/README.md) | `Quadrilateral2D4` + `Line2D2` | Volumetric locking relief (`Q1` vs `FIC Q1–Q1` vs `Q1–P0 DG0`), `mixed_up_elasticity_stabilized`, convergence & pressure plot |
| [High-Péclet Skew Advection: SUPG, YZβ/Codina DC & CIP (`dS`)](pure_bsd_dsl/high_peclet_skew_advection_shock_capturing_cip/README.md) | `Triangle2D3` | $\mathrm{Pe}_h \approx 500$, Galerkin vs SUPG vs YZβ+Codina DC (`0.0000` overshoot!) vs Continuous Interior Penalty (`dS`), 4-panel contour plot |
| [Complex-Valued (`complex128`) 2D Helmholtz Acoustic Waveguide](pure_bsd_dsl/complex128_helmholtz_acoustic_waveguide/README.md) | `Triangle2D6` + `Line2D3` | `scalar_type="complex128"` real/imag split C99 codegen, Sommerfeld absorbing Robin `ds(1)` ($p = e^{ikx}$, zero reflection), centerline & field plot |
| [Strongly Coupled 2D Partitioned ALE-FSI (Aitken Relaxation)](pure_bsd_dsl/partitioned_ale_fsi_flexible_channel/README.md) | `Triangle2D3` + `Line2D2` | `ale_navier_stokes_form`, `ale_mesh_motion_form`, `PartitionedFSICoupler` (Aitken `< 1e-9`), `CoSimulationApplication` JSON, convergence & deformed mesh plot |
| [3D Curved Surface Laplace–Beltrami Manifold (`Quadrilateral3D9`)](pure_bsd_dsl/surface_laplace_beltrami_3d_manifold/README.md) | `Quadrilateral3D9` + `Line3D3` | First-fundamental-form metric $\mathbf{g}=\mathbf{J}^T\mathbf{J}$, tangential gradients, co-normal `ds(1)` on curved 3D cylinder ($O(h^4)$ superconvergence), 3D surface plot |
| [Quadratic `DG2` SIPG (`dS`) & $H(\mathrm{div})$ `RT1` Flux Reconstruction](pure_bsd_dsl/dg2_sipg_and_hdiv_rt1_mixed_poisson/README.md) | `Triangle2D6` | Unshared `DG2` SIPG with zero strong Dirichlet BCs ($O(h^3)$) + mixed-orientation $H(\mathrm{div})$ `RT1` Piola reconstruction (`9.26e-14`) |
| [Higher-Order P3/P4 Lagrange, 3D Serendipity H20 & Exact IGA NURBS](pure_bsd_dsl/higher_order_p3_p4_serendipity_and_iga_nurbs/README.md) | `Triangle2D10/15`, `Hexahedra3D20`, NURBS | Exponential $p$-convergence (`P1`–`P4`), 3D `H20` serendipity (`2.22e-16`), exact rational NURBS quarter-annulus (`4.44e-16` arc err, $O(h^{3.09})$) |
| [3D Cut-FEM (Marching Tetrahedra) & 3D Non-Matching Surface Mortar](pure_bsd_dsl/cutfem_3d_and_non_matching_mortar_3d/README.md) | `Tetrahedra3D4`, `Hexahedra3D8` | 3D tilted-plane Cut-FEM Nitsche (`1.33e-15` Tet4 / `5.77e-13` Hex8) + 3D `2×2×2` vs `3×3×3` planar Mortar (`2.67e-15` Hex8 / `8.88e-15` Tet4) |
| [Live GPU / Kokkos / SYCL / OpenMP-Target Runtime CSR Assembly](pure_bsd_dsl/live_gpu_runtime_csr_assembly/README.md) | `Quadrilateral2D4`, `Tetrahedra3D4` | `form.compile_gpu_runtime` fused batch eval + atomic CSR scatter across `kokkos`/`sycl`/`openmp_target` (`1.18e-16` 2D elasticity & `5.55e-17` 3D nonlinear vs CPU) |
| [1D P3/P4 Curves, 2D/3D Serendipity Q8 Manifold & 3D Curved NURBS Shell](pure_bsd_dsl/serendipity_q8_manifold_1d_p4_and_curved_nurbs_shell/README.md) | `Line2D4/5`, `Quad2D8/3D8`, 3D NURBS | Tilted 1D P3/P4 curves, Q8 cantilever + `VON_MISES_STRESS`, 3D curved cylinder `Q3D8` (`1.11e-15`), 3D curved NURBS saddle shell (`4.44e-15`) |
| [3D Immersed Sphere Cut-FEM & 3D Bi-Material Mortar Elasticity](pure_bsd_dsl/cutfem_3d_immersed_sphere_and_bimaterial_mortar_3d/README.md) | `Tetrahedra3D4`, `Hexahedra3D8` | Curved 3D sphere Cut-FEM $O(h^2)$ convergence + 3D bi-material non-matching Mortar elasticity ($E_R/E_L = 4$, `4.16e-16` exact traction/slope jump) |
| [HPC Read-Only AOT Workflow & 3D Neo-Hookean Live GPU Runtime CSR](pure_bsd_dsl/hpc_aot_workflow_and_3d_hyperelastic_gpu_csr/README.md) | `Quadrilateral2D4`, `Hexahedra3D8` | Login-node `export_aot_manifest` → `0500` read-only compiler-free `KRATOS_SANDBOX_AOT_ONLY=1` (`4.44e-16`) + 3D Neo-Hookean beam via live Kokkos CSR (`2.78e-16` vs CPU) |
| [$H(\mathrm{curl})$ `N1curl` Maxwell & Taylor–Hood `P2–P1` Schur-GMRES Stokes](pure_bsd_dsl/hcurl_n1curl_maxwell_and_taylor_hood_schur_stokes/README.md) | `Triangle2D6` | Edge-element `N1curl` curl–curl (`1.41e-13`, automatic `SetDofTransform`) + inf-sup stable `P2–P1` cavity (`C.nnz = 0`, Schur GMRES `2.91e-10` vs LU) |

```sh
# Pure-BSD demos (zero FEniCSx required):
python3 sandbox/pure_bsd_dsl/<example_folder>/source/MainKratos.py
```

## UFL / FFCx Validation Benchmarks (Optional FEniCSx Fallback Backend)

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [3D Large-Deformation Neo-Hookean Cantilever](validation/neohookean_3d_cantilever_bending/README.md) | `Hexahedra3D8` + `Quadrilateral3D4` | Total Lagrangian hyperelasticity, `ufl.derivative`, tagged `ds(1)` tip traction, incremental load stepping |
| [2D Navier-Stokes Lid-Driven Cavity (Re = 100, 400)](validation/navier_stokes_lid_driven_cavity_re400/README.md) | `Triangle2D3` (P1–P1 mixed) | Equal-order mixed `(VELOCITY, PRESSURE)`, SUPG + PSPG stabilization, Re continuation vs Ghia et al. (1982) |
| [Quadratic P2–P2 Kovasznay Flow (Re = 40)](validation/kovasznay_flow_p2_p2/README.md) | `Triangle2D6` (P2–P2 mixed) | Quadratic mixed Navier–Stokes with viscous Laplacian in strong residual, $O(h^3)$ convergence vs Kovasznay (1948) |

## UFL / FFCx Multiphysics Use Cases

| Example | Geometry | Key Features |
| :--- | :--- | :--- |
| [Q2 Coupled Thermo-Mechanical Plate](use_cases/thermo_mechanical_coupled_plate/README.md) | `Quadrilateral2D9` + `Line2D3` | Quadratic Q2 elements, nonlinear $k(T)$ conductivity, Neumann heating `ds(1)` + Robin cooling `ds(2)`, thermal expansion coupling |
| [Transient Rotating-Pulse Advection-Diffusion (SUPG + BDF2)](use_cases/transient_advection_diffusion_supg_bdf2/README.md) | `Triangle2D3` | High-Péclet ($\mathrm{Pe} \sim 10^4$) swirling flow, SUPG stabilization, BDF2 buffer steps `(TEMPERATURE, 1)` & `(TEMPERATURE, 2)`, `ProcessInfo[DELTA_TIME]` |
| [4th-Order Nonlinear Cahn–Hilliard Spinodal Decomposition](use_cases/cahn_hilliard_phase_separation/README.md) | `Quadrilateral2D4` (Q1–Q1 mixed) | 4th-order nonlinear phase-field PDE split into mixed `(c, mu)`, Crank–Nicolson, automatic Newton linearization of cubic potential |
| [Monolithic Biot Poroelasticity (Terzaghi Consolidation)](use_cases/biot_poroelasticity_consolidation/README.md) | `Triangle2D3` + `Line2D2` (mixed) | Fully coupled monolithic `(DISPLACEMENT, PRESSURE)` solid-fluid consolidation, `ds(1)` load, vs exact Terzaghi analytical series |
| [3D Quadratic Elastodynamics P-Wave Propagation](use_cases/elastodynamics_wave_3d_tet10/README.md) | `Tetrahedra3D10` + `Triangle3D6` | Quadratic 3D tets, 2nd-order implicit elastodynamics (buffer size 3), time-varying `ds(1)` Gaussian pulse via `ProcessInfo[TIME]` |

## Running UFL / FFCx Examples

```sh
pip install fenics-ufl==2026.3.0 fenics-ffcx==0.12.0 fenics-basix==0.12.0 matplotlib
python3 <example_folder>/source/MainKratos.py
```
