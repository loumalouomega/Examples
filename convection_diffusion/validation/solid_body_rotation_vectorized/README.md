# Solid body rotation with and without FCT

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Solid body rotation with and without FCT](source)

## Case Specification
Pure convection of a slotted cylinder, a cone and a smooth hump, which is the usual test for the boundedness of transport schemes (Zalesak, 1979; LeVeque, 1996). It is solved with the standalone explicit thermal stage (`vectorized_thermal_stage`).

* Unit square, 128x128 cells divided into triangles
* Velocity (-2&pi;(y-0.5), 2&pi;(x-0.5)), so a revolution takes 1 _s_
* Three bodies of radius 0.15: a cylinder of height 1 with a slot of width 0.05 at (0.5,0.75), a cone at (0.5,0.25) and a cosine hump of height 0.5 at (0.25,0.5)
* No diffusion, and zero temperature in the boundary
* SSPRK3 with a maximum CFL number of 0.5

`MainKratos.py` solves the same problem with three options of the `thermal_settings`:
* the orthogonal subscales stabilization (OSS) alone
* OSS and the crosswind `discontinuity_capturing`
* the flux corrected transport, `fct`

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 2 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
After a revolution the exact solution is the initial condition. The minimum and the maximum are the ones of the complete simulation.

| Method | Minimum | Maximum | L<sub>1</sub> error | L<sub>2</sub> error |
|---|---|---|---|---|
| OSS | -0.365 | 1.326 | 0.0489 | 0.1340 |
| OSS and crosswind diffusion | -0.231 | 1.262 | 0.0466 | 0.1300 |
| FCT | -2.6e-24 | 1.000 | 0.0175 | 0.0682 |

Only FCT keeps the temperature in [0, 1]. It has also the lowest error, because the low order solution is corrected with the antidiffusive fluxes of the consistent mass matrix. OSS uses the lumped mass matrix: this delays the bodies and leaves oscillations behind them. The crosswind diffusion reduces the oscillations but it does not remove them. The flat top of the cone with FCT is the clipping of the extrema, which is a known property of the limiter.

<p align="center">
  <img src="data/solid_body_rotation_fields.png" alt="Temperature after a revolution. Pink: below 0. Orange: above 1." style="width: 1000px;"/>
</p>

Temperature after a revolution. The values below 0 are in pink and the values above 1 are in orange.

<p align="center">
  <img src="data/solid_body_rotation_sections.png" alt="Sections of the temperature after a revolution" style="width: 800px;"/>
</p>

## References
* Zalesak, S. T. (1979). Fully multidimensional flux-corrected transport algorithms for fluids. _Journal of Computational Physics_, 31, 335-362.
* LeVeque, R. J. (1996). High-resolution conservative algorithms for advection in incompressible flow. _SIAM Journal on Numerical Analysis_, 33, 627-665.
* Kuzmin, D. (2009). Explicit and implicit FEM-FCT algorithms with flux linearization. _Journal of Computational Physics_, 228, 2517-2534.
