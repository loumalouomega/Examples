# Plate-fin heat sink cooled by air

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Plate-fin heat sink cooled by air](source)

## Case Specification
3D conjugate heat transfer in a plate-fin heat sink, which cools a chip with a forced flow of air. The fluid and the solid are solved together with the explicit solver, in a single mesh with common nodes in their interface.

* Periodic cell of the heat sink, from the middle of a fin to the middle of the gap between fins: channel of 80x20x3 _mm_ with a base of 20x2 _mm_ and a fin of 10 _mm_ of height (half thickness: 0.5 _mm_)
* Chip: heat flux of 2500 _W/m<sup>2</sup>_ in the bottom of the base (0.15 _W_ in the cell)
* Air at 300 _K_ with an inlet velocity of 0.2 _m/s_. Viscosity and conductivity with the Sutherland law, and buoyancy with the Boussinesq approximation
* Symmetry in both lateral planes, no-slip in the bottom, the top and the solid. The rest of the walls are adiabatic
* Solid: conductivity 2 _W/m·K_
* The structured mesh of tetrahedra is created by `create_mesh.py` when the case is run

The time step of an explicit solver is limited by the diffusivity of the solid, so the case uses the `staggered` scheme with `thermal_subcycling`: several substeps of the temperature for each one of the flow. Only the steady state is wanted, and it does not depend on the heat capacity of the solid. This is used to reach it sooner, with a **heat capacity of the solid (10<sup>4</sup> _J/m<sup>3</sup>·K_) much lower than the one of any real material**: the transient has no physical meaning. Note also that the conductivity is the one of a filled polymer. The one of aluminium (around 200 _W/m·K_) would need a time step 100 times lower.

The mesh is coarse (5 elements between the fin and the middle of the gap, and 2 in the base), so this is a demonstration of a 3D coupled case, not a mesh-converged value of the thermal resistance.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 30 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
| Quantity at 3.0 s | Value |
|---|---|
| Maximum temperature | 92.1 °C |
| Thermal resistance of the cell, (T<sub>max</sub> - T<sub>inlet</sub>)/power | 435 K/W |
| Heat through the outlet / power of the chip | 1.005 |
| Pressure drop | 0.068 Pa |

In the steady state all the heat of the chip has to leave through the outlet, so the third value measures both the conservation and how far the solution is from the steady state.

<p align="center">
  <img src="data/heat_sink_fields.png" alt="Temperature in the middle of the fin and velocity in the middle of the gap" style="width: 800px;"/>
</p>

In front of the fin there is an undershoot of 2 _K_ below the inlet temperature, because OSS does not bound the temperature (FCT cannot be used with `solid_regions`). There is also a colder spot in the lower corner of the outlet. The solver removes the velocity that would enter through the outlet, so the velocity of those elements is not divergence-free and the conservative form of the temperature equation moves their temperature towards the reference one. It is far enough from the heat sink: with the outlet at x = 50 _mm_ the maximum temperature changes 0.15 _K_.

The solid line is the contour of the heat sink in the plane of the temperature, and the dashed line is its projection in the plane of the velocity.

<p align="center">
  <img src="data/heat_sink_evolution.png" alt="Evolution of the maximum temperature and the heat balance" style="width: 800px;"/>
</p>

## References
* Incropera, F. P., DeWitt, D. P., Bergman, T. L. and Lavine, A. S. (2007). _Fundamentals of Heat and Mass Transfer_. Wiley.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
