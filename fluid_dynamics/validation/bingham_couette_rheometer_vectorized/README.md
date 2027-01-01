# Couette flow of a Bingham fluid

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Couette flow of a Bingham fluid](source)

## Case Specification
Bingham fluid between two concentric cylinders, as in a rheometer. The inner cylinder moves and the fluid is at rest beyond the radius where the stress is equal to the yield stress. It tests the `rheology` options of the `viscosity_settings`. Unlike in the flow of a channel, the streamlines are curved, so the solution is wrong if the viscous term does not have the symmetric gradient.

* Inner radius 1 _m_, with a tangential velocity of 1 _m/s_. Outer radius 2 _m_, at rest
* Density 1 _kg/m<sup>3</sup>_, plastic viscosity 1 _Pa·s_ and yield stress 4.555 _Pa_
* 16x80 cells divided into triangles, SSPRK3

With a shear stress &tau;<sub>i</sub>/r<sup>2</sup>, the yield radius is r<sub>y</sub> = &radic;(&tau;<sub>i</sub>/&tau;<sub>y</sub>) and the angular velocity is

&omega;(r) = &tau;<sub>i</sub>/2&mu; (1/r<sup>2</sup> - 1/r<sub>y</sub><sup>2</sup>) - &tau;<sub>y</sub>/&mu; ln(r<sub>y</sub>/r) for r < r<sub>y</sub>

The yield stress is chosen so that r<sub>y</sub> = 1.5 _m_. The apparent viscosity of the material at rest would be infinite, so the solver needs a `maximum_viscosity`, which also limits the time step of the explicit scheme: its cost is proportional to this value. `MainKratos.py` solves the problem with three values. With a maximum viscosity the material below the yield stress is a very viscous fluid, and this model has an exact solution too.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 15 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
Maximum errors of the tangential velocity, compared with the exact solution of the ideal Bingham fluid and with the one of the fluid with maximum viscosity:

| Maximum viscosity / plastic viscosity | Error, ideal Bingham fluid | Error, fluid with maximum viscosity |
|---|---|---|
| 20 | 0.0734 | 0.0016 |
| 40 | 0.0371 | 0.0016 |
| 80 | 0.0186 | 0.0017 |

The error of the discretization (second column of errors) is small. The difference with the ideal fluid is the one of the model, and it is inversely proportional to the maximum viscosity.

<p align="center">
  <img src="data/bingham_couette.png" alt="Tangential velocity and apparent viscosity" style="width: 1000px;"/>
</p>

## References
* Bird, R. B., Dai, G. C. and Yarusso, B. J. (1983). The rheology and flow of viscoplastic materials. _Reviews in Chemical Engineering_, 1, 1-70.
* Papanastasiou, T. C. (1987). Flows of materials with yield. _Journal of Rheology_, 31, 385-404.
