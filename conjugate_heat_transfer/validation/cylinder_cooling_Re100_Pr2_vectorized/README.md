# Cylinder cooling Re = 100 and Pr = 2 (explicit solver)

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Cylinder cooling Re = 100 and Pr = 2 (explicit solver)](source)

## Case Specification
Variation of the [cylinder cooling Re = 100 and Pr = 2](../cylinder_cooling_Re100_Pr2/README.md) with the explicit solver of the vectorized CFD stage. In the original example the fluid and the solid are coupled iteratively with a mapping between two meshes. Here both are in the same mesh, with common nodes in the interface, and the temperature is solved in both at once (`solid_regions` of the `thermal_settings`): there are neither coupling iterations nor mapping.

* Channel of 5x2 _m_ with slip walls. Solid cylinder of radius 0.0625 _m_ in (0.9375,1)
* Inlet: velocity 1 _m/s_ and temperature 0. The initial temperature of the cylinder is 1 _K_
* Fluid: density 1 _kg/m<sup>3</sup>_, viscosity 1.25e-3 _Pa·s_, specific heat 1000 _J/kg·K_ and conductivity 0.625 _W/m·K_, so Re = 100 and Pr = 2
* Solid: density 4 _kg/m<sup>3</sup>_, specific heat 250 _J/kg·K_ and conductivity 6.25 _W/m·K_
* 10488 triangles in the fluid and 1200 in the solid, SSPRK3, 10 _s_

There are two differences with the original example. The cylinder has a heat source of 1000 _W/m<sup>3</sup>_, so it reaches an equilibrium temperature where the heat transfer can be compared. And the conductivity of the solid is 10 times the one of the fluid instead of 3200 times, because the diffusivity of the solid limits the time step of an explicit scheme. Even so, the case uses the `staggered` scheme with `thermal_subcycling`. The source is nodal, so `MainKratos.py` reduces its value in the nodes of the interface, which would also heat the adjacent fluid elements.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 25 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
Mean values between t = 8 and t = 10 _s_. The same problem was also solved with the partitioned solver of the original example, in this mesh and in a uniform refinement of it (not included here):

| Case | Mean T of the solid [K] | Maximum T of the solid [K] | Mean T of the interface [K] | Nusselt number |
|---|---|---|---|---|
| Explicit monolithic coupling, this mesh | 0.933 | 1.056 | 0.855 | 7.31 |
| Implicit partitioned coupling, this mesh | 0.891 | 1.010 | 0.813 | 7.71 |
| Implicit partitioned coupling, refined mesh | 0.901 | 1.056 | 0.823 | 7.63 |

The Nusselt number is computed with the power that leaves the solid (the source minus the change of its energy) and the mean temperature of the interface. The correlation of Churchill and Bernstein gives 7.6 for a cylinder without walls.

The explicit solver gives a Nusselt number 4% lower than the partitioned one in the refined mesh. To find the origin of this difference, the steady temperature equation was solved independently (implicit, SUPG) with the velocity of each solver at several instants: it gives 7.25 with the velocity of the explicit solver (10 _s_) and between 7.45 and 7.63 with the one of the partitioned solver (8 to 10 _s_). So most of the difference comes from the flow around the cylinder, and not from the temperature equation or the coupling. The vortex street is also weaker in the explicit solver. In the [100 Re cylinder](../../../fluid_dynamics/validation/body_fitted_cylinder_100Re_vectorized/README.md) this kind of difference is reduced when the mesh is refined, but this case has not been run long enough in a refined mesh to confirm it here.

<p align="center">
  <img src="data/cylinder_cooling_fields.png" alt="Velocity and temperature" style="width: 800px;"/>
</p>

The temperature is continuous in the interface by construction.

<p align="center">
  <img src="data/cylinder_cooling_temperatures.png" alt="Evolution of the temperatures of the cylinder" style="width: 600px;"/>
</p>

## References
* Wang, Z., Colin, F., Le, G. and Zhang, J. (2017). Counter-extrapolation method for conjugate heat and mass transfer with interfacial discontinuity. _International Journal of Numerical Methods for Heat and Fluid Flow_, 27, 2231-2258.
* Churchill, S. W. and Bernstein, M. (1977). A correlating equation for forced convection from gases and liquids to a circular cylinder in crossflow. _Journal of Heat Transfer_, 99, 300-306.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
