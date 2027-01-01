# Thermo-mechanical brake

**Kratos version:** Development branch, with the frictional laws and the thermo-mechanical solver of the *ContactStructuralMechanicsApplication*

**Source files:** [Thermo-mechanical brake](source)

## Case Specification

A brake pad stops a moving rail. The friction generates heat, the surfaces become hotter and the friction coefficient decreases, which is known as brake fade. The velocity of the rail is not imposed: in each step it is reduced with the friction force, until it stops.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*
- *ConvectionDiffusionApplication*

The solver is `contact_thermo_mechanical_solver`, which iterates in each step between the structural and the thermal problems until both converge.

| | Rail | Pad |
|---|---|---|
| Elastic modulus [_Pa_] | 2.1E+11 | 1.0E+09 |
| Poisson ratio | 0.3 | 0.3 |
| Density [_kg/m&sup3;_] | 7200 | 3000 |
| Conductivity [_W/(m K)_] | 50 | 10 |
| Specific heat [_J/(kg K)_] | 500 | 900 |

- The pad has a length of 0.1 _m_, and is pressed 0.1 _mm_, which gives a pressure of about 10 _MPa_
- The rail moves initially at 10 _m/s_, with a mass of 3000 _kg_ by unit of thickness
- The initial temperature is 20 _&deg;C_. The pad receives 15% of the heat (`frictional_heat_partition`)
- The friction coefficient is 0.4 (`Coulomb`), or it decreases linearly from 0.4 at 20 _&deg;C_ to zero at 600 _&deg;C_ (`ThermalCoulomb`)

The properties are illustrative. There is no heat conduction between the surfaces. The analysis is quasi-static, the inertia is only considered in the movement of the rail.

To run both cases and create the figures (with Matplotlib):

```
python3 MainKratos.py
python3 plot_results.py
```

The mesh is created with `create_mesh.py`. The contact process has `tangent_factor` = 1.0, and as the slip has always the same direction `slip_step_reset_frequency` = 0, so the nodes keep the slip state from one step to the next. With a reset in each step the contact is lost.

## Results

<p align="center">
  <img src="data/thermal_brake.png" alt="Velocity, friction and temperature" style="width: 900px;"/>
</p>

| | Time to stop | Distance | Heat/initial kinetic energy |
|---|---|---|---|
| `Coulomb` | 0.0710 _s_ | 0.3535 _m_ | 0.997 |
| Analytical (constant deceleration) | 0.0708 _s_ | 0.3539 _m_ | 1 |
| `ThermalCoulomb` | 0.0908 _s_ | 0.4416 _m_ | 0.997 |

With `ThermalCoulomb` the friction coefficient decreases to 0.30, and the rail needs 25% more distance to stop. Near the end the surfaces cool, as less heat is generated, and the friction is partially recovered.

The temperature of the rail surface is the highest just after the pad. The heat only reaches about 1 _mm_ during the stop. This gradient is large for the size of the elements, and there are small oscillations: some nodes near the surface are up to 15 degrees below the initial temperature.

<p align="center">
  <img src="data/temperature.png" alt="Temperature after 40 ms" style="width: 900px;"/>
</p>
