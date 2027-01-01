# Body-fitted 100 Re cylinder with passive scalars (explicit solver)

**Kratos version:** Development branch with the vectorized thermal solver

**Source files:** [Body-fitted 100 Re cylinder with passive scalars (explicit solver)](source)

## Case Specification
Variation of the [body-fitted 100 Re cylinder](../body_fitted_cylinder_100Re/README.md) with the explicit solver of the vectorized CFD stage. It has the same geometry, mesh, material and boundary conditions, and it adds two passive scalars which show the mixing in the vortex street.

* Channel of 5x1 _m_. Cylinder of radius 0.1 _m_ in (1.25,0.5)
* Density 1 _kg/m<sup>3</sup>_ and viscosity 2e-3 _Pa·s_, so Re = 100 with the mean velocity of the inlet and the diameter
* Parabolic velocity with maximum 1.5 _m/s_ in the inlet, which is also the initial condition. No-slip walls and cylinder
* Two scalars with diffusivity 10<sup>-5</sup> _m<sup>2</sup>/s_ and FCT. The first one enters by the upper half of the inlet (`MIXTURE_FRACTION`) and the second one by the lower half (`AUX_DISTANCE`), so their sum must be 1 in every point
* 5778 triangles, SSPRK3, 25 _s_

The stage does not provide the reactions of the velocity. `MainKratos.py` computes the force on the cylinder with the weak form of the momentum equation in the elements around it, which is more accurate than the integral of the traction.

## How to run
```
cd source
python3 MainKratos.py
python3 plot_results.py
```
The solver is explicit, so its cost is proportional to the number of substeps. In the CPU it takes about 25 minutes (one thread). The results below were obtained in the CPU. The solver has also a GPU backend, which is selected with `"parallel_type" : "gpu"` in the `problem_data` of `ProjectParameters.json` and requires `cupy`, but this example has not been tested with it.

## Results
Drag and lift coefficients (with the mean velocity of the inlet) and Strouhal number in the periodic regime. The two cases were also solved with the implicit monolithic solver of the original example (ASGS stabilization, time steps of 0.02 and 0.01 _s_), and both solvers were run with a uniform refinement of the mesh (23112 triangles, not included here):

| Case | Strouhal number | Mean C<sub>D</sub> | Amplitude of C<sub>L</sub> |
|---|---|---|---|
| Explicit solver, this mesh | 0.231 | 2.718 | 0.80 |
| Explicit solver, refined mesh | 0.267 | 2.787 | 0.90 |
| Implicit monolithic solver, this mesh | 0.249 | 2.880 | 1.20 |
| Implicit monolithic solver, refined mesh | 0.270 | 2.816 | 0.95 |

Neither of the solvers is converged in the mesh of this example, where they differ by 7% in the Strouhal number, 6% in the drag and 33% in the lift. With the refined mesh the differences are 1%, 1% and 6%: the results of both solvers approach each other. The explicit solver uses the lumped mass matrix, whose dispersion error reduces the frequency of the vortices. The values of the refined mesh are the mean of a few periods only (2 in the explicit solver and 4 in the monolithic one).

The scalars stay in [-2e-18, 1.000000] during the whole simulation, and the maximum difference between their sum and 1 is 1e-11.

<p align="center">
  <img src="data/cylinder_100Re_fields.png" alt="Velocity and scalar of the upper half of the inlet" style="width: 800px;"/>
</p>

<p align="center">
  <img src="data/cylinder_100Re_forces.png" alt="Drag and lift coefficients" style="width: 800px;"/>
</p>

## References
* Sch&auml;fer, M. and Turek, S. (1996). Benchmark computations of laminar flow around a cylinder. In _Flow Simulation with High-Performance Computers II_, 547-566.
* Codina, R. (2002). Stabilized finite element approximation of transient incompressible flows using orthogonal subscales. _Computer Methods in Applied Mechanics and Engineering_, 191, 4295-4321.
* Kuzmin, D. (2009). Explicit and implicit FEM-FCT algorithms with flux linearization. _Journal of Computational Physics_, 228, 2517-2534.
