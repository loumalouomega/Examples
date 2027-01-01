# Velocity dependent friction

**Kratos version:** Development branch, with the frictional laws of the *ContactStructuralMechanicsApplication*

**Source files:** [Velocity dependent friction](source)

## Case Specification

A block is pressed against a base and pulled by springs, whose other end (the loading point) has an imposed displacement. This is the spring-slider system, used to characterise the laws of friction where the friction coefficient depends on the slip velocity and its history. The results are compared with closed-form solutions, or with the equations of a rigid block integrated with SciPy.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*

The block has 0.1 x 0.02 _m_ and the base 0.3 x 0.02 _m_, in plane strain. The material is linear elastic (E = 2.0E+11 _Pa_, &nu; = 0.3). The pressure on the block is 1.0E+06 _Pa_, so the normal force is 100 _kN_ by unit of thickness. The mass of the block is 157 _kg_. The springs are three trusses.

| Case | Law | Analysis | Stiffness of the springs |
|---|---|---|---|
| `curve_static_dynamic` | `StaticDynamicCoulomb` | Quasi-static, the velocity grows exponentially up to about 1 _m/s_ | 1.0E+10 _N/m_ |
| `curve_stribeck` | `Stribeck` | The same | 1.0E+10 _N/m_ |
| `curve_lugre` | `LuGre` | The same, but slower | 1.0E+10 _N/m_ |
| `rate_and_state` | `RateAndState` | Quasi-static, velocity steps 1 &rarr; 10 &rarr; 1 _&mu;m/s_ | 2.0E+08 _N/m_ |
| `stick_slip_static_dynamic` | `StaticDynamicCoulomb` | Dynamic, loading point at 0.1 _m/s_ | 4.0E+06 _N/m_ |
| `stick_slip_lugre` | `LuGre` | The same | 4.0E+06 _N/m_ |

The parameters of the laws are in [cases.json](source/cases.json). To run the cases and create the figures:

```
python3 MainKratos.py
python3 plot_results.py
```

The first script accepts the names of the cases as arguments. The second one needs Matplotlib and SciPy. The mesh is created with `create_mesh.py`.

Two settings of the contact process are important:
- `tangent_factor` is 1.0. With 2.5E-02, the default value of previous versions, the traction of some nodes can converge to the direction of the slip, instead of the opposite one.
- `search_factor` is 20.0. The elements of the base are much larger than the ones of the block, and with the default value (3.5) some pairs are not found.

## Results

### Friction coefficient and velocity

<p align="center">
  <img src="data/friction_velocity.png" alt="Friction coefficient as a function of the velocity" style="width: 900px;"/>
</p>

The maximum relative error above 0.02 _m/s_ is 2E-06 for `StaticDynamicCoulomb`, 1E-05 for `Stribeck` and 7E-03 for `LuGre`. The last one is larger because the comparison is with its steady state, and its bristles need some slip to reach it.

### Velocity steps with rate and state friction

When the velocity increases the friction grows at first (direct effect), and then it decreases to a lower value as the contacts are renewed (evolution effect). The opposite happens when it decreases. With these parameters (a < b) the steady friction decreases with the velocity, but the springs are stiffer than the critical value, 5.0E+07 _N/m_, so the sliding is stable.

<p align="center">
  <img src="data/rate_and_state.png" alt="Spring force with the rate and state law" style="width: 800px;"/>
</p>

After the first 20 _s_ the root mean square of the difference is 41 _N_ and the maximum 190 _N_, for a force of about 60 _kN_.

### Stick-slip

With a soft spring and inertia the block alternates between stick and slip.

<p align="center">
  <img src="data/stick_slip.png" alt="Spring force in the stick-slip" style="width: 800px;"/>
</p>

| Law | Maximum force | Reference | Root mean square of the difference |
|---|---|---|---|
| `StaticDynamicCoulomb` | 41181 _N_ | 41119 _N_ | 747 _N_ |
| `LuGre` | 39822 _N_ | 39788 _N_ | 628 _N_ |

The difference comes mainly from a small shift of the time of the slips, which accumulates from one to the next.

## References

- J. H. Dieterich. Modeling of rock friction: 1. Experimental results and constitutive equations. *Journal of Geophysical Research*, 84, 1979.
- A. Ruina. Slip instability and state variable friction laws. *Journal of Geophysical Research*, 88, 1983.
- C. Canudas de Wit, H. Olsson, K. J. Åström, P. Lischinsky. A new model for control of systems with friction. *IEEE Transactions on Automatic Control*, 40(3), 419-425, 1995.
