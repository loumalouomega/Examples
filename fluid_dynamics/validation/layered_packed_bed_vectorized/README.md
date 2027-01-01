# Layered packed bed

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Layered packed bed](source)

## Case Specification
Flow through a packed bed with two parallel layers of different permeability, which release heat. It combines the Brinkman-Forchheimer drag (`porous_regions`), the temperature equation with a volumetric source and a passive scalar with FCT, and all the results can be compared with an analytic balance.

* Channel of 5x1 _m_ with slip walls. The bed is in 1 < x < 4. The interface between its layers is y = 0.5
* Permeability: 0.01 _m<sup>2</sup>_ in the upper layer and 0.0025 _m<sup>2</sup>_ in the lower one. Forchheimer coefficient: 0.5
* Density 1 _kg/m<sup>3</sup>_, viscosity 0.01 _Pa·s_, specific heat 1 _J/kg·K_ and conductivity 0.001 _W/m·K_
* Inlet: velocity 1 _m/s_, temperature 0 and scalar 1. The scalar is 0 in the initial condition
* Heat source of 1/3 _W/m<sup>3</sup>_ in the bed
* 150x40 cells divided into triangles, SSPRK3, 20 _s_

Far from its ends, the pressure gradient G is the same in both layers:

G = &mu;u/K + &rho;C<sub>F</sub>u<sup>2</sup>/&radic;K

With the condition that the mean velocity is 1 _m/s_, this gives the pressure gradient and the velocity of each layer. The outlet temperature is the power of the source divided by &rho;c<sub>p</sub>Q, and the mean residence time of the scalar is the volume of the channel divided by the flow rate.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 5 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
| Quantity | Computed | Exact | Difference |
|---|---|---|---|
| Pressure gradient [Pa/m] | 8.9295 | 8.8820 | +0.53% |
| Velocity of the upper layer [m/s] | 1.2400 | 1.2366 | +0.28% |
| Velocity of the lower layer [m/s] | 0.7659 | 0.7634 | +0.33% |
| Outlet temperature [K] | 1.0111 | 1.0111 | -0.00% |
| Mean residence time [s] | 4.9728 | 5.0000 | -0.54% |

The exact outlet temperature includes that the nodal source extends half an element out of the bed. The difference of the velocities and the pressure gradient is produced by the layer between both flows, which the Brinkman viscosity makes of finite width and which the balance does not consider.

<p align="center">
  <img src="data/packed_bed_fields.png" alt="Velocity, pressure and temperature" style="width: 800px;"/>
</p>

The lower layer has less flow, so it is hotter. The scalar front leaves the channel in two steps, one for each layer:

<p align="center">
  <img src="data/packed_bed_outlet.png" alt="Flow-weighted scalar and temperature in the outlet" style="width: 600px;"/>
</p>

## References
* Nield, D. A. and Bejan, A. (2017). _Convection in Porous Media_. Springer.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
* Kuzmin, D. (2009). Explicit and implicit FEM-FCT algorithms with flux linearization. _Journal of Computational Physics_, 228, 2517-2534.
