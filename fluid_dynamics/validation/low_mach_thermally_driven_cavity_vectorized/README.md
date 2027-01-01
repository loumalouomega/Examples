# Low Mach thermally driven cavity (explicit solver)

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Low Mach thermally driven cavity (explicit solver)](source)

## Case Specification
Variation of the [low Mach thermally driven cavity](../low_mach_thermally_driven_cavity/README.md) with the explicit low-Mach solver of the vectorized CFD stage. It is the case T2 of the benchmark by Le Qu&eacute;r&eacute; et al. (2005): the viscosity and the conductivity change with the temperature, and the results can be compared with the reference solution.

* Square cavity. Left wall at 960 _K_, right wall at 240 _K_, adiabatic horizontal walls (&epsilon; = &Delta;T/2T<sub>0</sub> = 0.6, far out of the range of the Boussinesq approximation)
* Ideal gas with R = 287 _J/kg·K_, &gamma; = 1.4 and Pr = 0.71
* Sutherland law in the viscosity and the conductivity: &mu;<sup>*</sup> = 1.68e-5 _Pa·s_, T<sup>*</sup> = 273 _K_, S = 110.5 _K_
* Initial pressure 101325 _Pa_ with the density of T<sub>0</sub> = 600 _K_. The cavity is closed: the thermodynamic pressure changes so that the mass is constant
* The size of the cavity (0.0671 _m_) gives Ra = 10<sup>6</sup>
* 40x40 cells divided into triangles, concentrated towards the walls, and SSPRK3

The Nusselt numbers are computed with the reactions of the temperature in the walls (`REACTION_FLUX`), with the conductivity of T<sub>0</sub>.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 40 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
| Quantity | Computed | Reference | Difference |
|---|---|---|---|
| Nu, hot wall | 8.6490 | 8.6866 | -0.433% |
| Nu, cold wall | 8.6668 | 8.6866 | -0.228% |
| P/P<sub>0</sub> | 0.924298 | 0.924487 | -0.020% |

These are the values after 15.9 _s_. The benchmark requires differences below 1% in the Nusselt number and below 0.05% in the pressure.

<p align="center">
  <img src="data/low_mach_cavity_fields.png" alt="Temperature, density and velocity" style="width: 1000px;"/>
</p>

<p align="center">
  <img src="data/low_mach_cavity_convergence.png" alt="Evolution of the Nusselt numbers and the thermodynamic pressure" style="width: 800px;"/>
</p>

## References
* Le Qu&eacute;r&eacute;, P., Weisman, C., Paill&egrave;re, H., Vierendeels, J., Dick, E., Becker, R., Braack, M. and Locke, J. (2005). Modelling of natural convection flows with large temperature differences: a benchmark problem for low Mach number solvers. Part 1. Reference solutions. _ESAIM: Mathematical Modelling and Numerical Analysis_, 39, 609-616.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
