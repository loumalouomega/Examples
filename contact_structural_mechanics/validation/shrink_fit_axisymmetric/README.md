# Axisymmetric shrink fit

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Current head

**Source files:** [Axisymmetric shrink fit](https://github.com/KratosMultiphysics/Examples/tree/master/contact_structural_mechanics/validation/shrink_fit_axisymmetric/source)

## Case Specification

A steel shaft is assembled in an aluminium hub with an interference, and then it is pushed out. It is modelled with axisymmetric elements and axisymmetric mortar contact conditions, with non-matching meshes.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*
- *LinearSolversApplication*

| | Shaft | Hub |
|---|---|---|
| Inner radius | - | 50 _mm_ |
| Outer radius | 50.05 _mm_ | 100 _mm_ |
| Length | 100 _mm_ | 100 _mm_ |
| Elastic modulus (E) | 2.1E+11 _Pa_ | 7.0E+10 _Pa_ |
| Poisson ratio (&nu;) | 0.30 | 0.33 |

1. In the first step the interference (0.05 *mm* in the radius) is closed.
2. In the next 12 steps the base of the shaft is moved 0.12 *mm*. The base of the hub is fixed in the axial direction.

The first step is solved with the frictionless ALM formulations (scalar and vector multiplier). The complete problem is solved with the frictional one (`ALMContactFrictional`), for three friction coefficients.

The cases are computed with `python3 MainKratos.py` (add `--vtk` to write the VTK files), and the figures with `python3 plot_results.py`. The mesh is created with `create_mesh.py`.

### Settings of the friction

The direction of the slip in the axial direction is not uniform after the first step, so it has to be reversed in a part of the surface when the shaft is pushed. With the default values (`"slip_augmentation_coefficient" : 0.0`) this needs many steps, and the force depends on the size of the step. This also happens with the plane strain conditions. In this case these values are used:

```json
"tangent_factor"                : 1.0,
"slip_augmentation_coefficient" : 1.0
```

With increments of 0.02 *mm*, instead of 0.01 *mm*, one node returned to stick with a friction coefficient of 0.10 and the force decreased slowly.

## Results

### Shrink fit

The solution of *Lamé* for a shaft and a hub with free ends gives a uniform contact pressure of 31.39 *MPa*. In both frictionless formulations the mean value of the nodal pressures is 0.9996 times the analytical one, and all of them are between 0.9989 and 1.0128.

<p align="center">
  <img src="data/stress.png" alt="Stresses in the middle section." style="width: 600px;"/>
</p>

### Push-out

`F` is the reaction in the base of the shaft in the last step, `N` the integral of the computed contact pressure, and the analytical force is the friction coefficient multiplied by the pressure of *Lamé* and the area.

| Friction coefficient (&mu;) | F | F / (&mu; N) | F / analytical |
|---|---|---|---|
| 0.05 | 49.77 _kN_ | 0.998 | 1.009 |
| 0.10 | 100.45 _kN_ | 0.998 | 1.019 |
| 0.15 | 151.86 _kN_ | 0.997 | 1.027 |

The force is a bit higher than the analytical one, and the difference is proportional to the friction coefficient. The friction compresses the shaft in the axial direction, so it expands in the radial one and the contact pressure increases. This is not considered in the analytical solution.

<p align="center">
  <img src="data/push_out.png" alt="Push-out force." style="width: 600px;"/>
</p>

## References
S. P. Timoshenko, J. N. Goodier. *Theory of Elasticity*. McGraw-Hill, 1970
