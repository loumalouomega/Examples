# Taylor-Green vortex at Re = 1600

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Taylor-Green vortex at Re = 1600](source)

## Case Specification
Transition to turbulence and decay of the 3D Taylor-Green vortex, solved with different turbulence models. With a coarse mesh the dissipation is mostly produced by the numerical scheme and the turbulence model, which makes it a good test to compare them.

* Initial velocity (sin x cos y cos z, -cos x sin y cos z, 0) and the corresponding pressure
* Density 1 and viscosity 1/1600
* The flow keeps the symmetries of the initial condition, so only the cube [0, &pi;]<sup>3</sup> is solved, which is 1/8 of the periodic box. The normal velocity is fixed in its faces
* 32<sup>3</sup> cells divided into 6 tetrahedra each (equivalent to 64<sup>3</sup> cells in the periodic box). `create_mesh.py` creates the mesh when the case is run
* SSPRK3 with a maximum CFL number of 0.5, until t = 12

`MainKratos.py` solves five cases, which can also be given as arguments (for example `python3 MainKratos.py wale`): the orthogonal subscales stabilization (OSS) alone, with the `dynamic_subscales`, and with each one of the models of `turbulence_model` (`smagorinsky`, `wale` and `vreman`).

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 12 minutes for each model (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
| Model | Energy, t = 12 | Maximum dissipation rate | Time of the maximum | Maximum enstrophy | Resolved viscous dissipation at the maximum |
|---|---|---|---|---|---|
| OSS | 0.0536 | 0.0122 | 5.8 | 2.32 | 22% |
| OSS, dynamic subscales | 0.0537 | 0.0122 | 5.8 | 2.33 | 22% |
| OSS and Smagorinsky | 0.0515 | 0.0124 | 5.9 | 2.14 | 20% |
| OSS and WALE | 0.0529 | 0.0122 | 5.9 | 2.27 | 22% |
| OSS and Vreman | 0.0520 | 0.0124 | 5.9 | 2.19 | 21% |

The dissipation rate is -dE/dt, where E is the mean kinetic energy. The last column is the part of it produced by the viscosity in the resolved scales, 2&nu; times the enstrophy. The rest is the dissipation of the stabilization and of the turbulence model.

<p align="center">
  <img src="data/taylor_green_energy.png" alt="Kinetic energy and dissipation rate" style="width: 1000px;"/>
</p>

This mesh is not enough to solve the flow at this Reynolds number (the reference simulations use 512<sup>3</sup> cells or more in the periodic box). The maximum dissipation takes place at t = 6, while in the resolved flow it is at t &asymp; 9 (Brachet et al., 1983), and most of the dissipation is not the resolved one. The stabilization already dissipates enough energy in this mesh, so the turbulence models add little to it. The results have to be read as a comparison between models and not as a converged solution.

## References
* Brachet, M. E., Meiron, D. I., Orszag, S. A., Nickel, B. G., Morf, R. H. and Frisch, U. (1983). Small-scale structure of the Taylor-Green vortex. _Journal of Fluid Mechanics_, 130, 411-452.
* Nicoud, F. and Ducros, F. (1999). Subgrid-scale stress modelling based on the square of the velocity gradient tensor. _Flow, Turbulence and Combustion_, 62, 183-200.
* Vreman, A. W. (2004). An eddy-viscosity subgrid-scale model for turbulent shear flow: algebraic theory and applications. _Physics of Fluids_, 16, 3670-3681.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
