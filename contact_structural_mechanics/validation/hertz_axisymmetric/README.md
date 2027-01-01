# Axisymmetric Hertz benchmark

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Current head

**Source files:** [Axisymmetric Hertz benchmark](https://github.com/KratosMultiphysics/Examples/tree/master/contact_structural_mechanics/validation/hertz_axisymmetric/source)

## Case Specification

Two variants of the *Hertz* problem are solved with axisymmetric elements and axisymmetric mortar contact conditions:

- `hertz_sphere_plane`: a sphere against a rigid plane.
- `hertz_two_spheres`: two deformable spheres of the same radius, where the lower one is 100 times softer. The meshes do not match.

Both are solved with the frictionless ALM formulations, with a scalar (`ALMContactFrictionless`) and with a vector Lagrange multiplier (`ALMContactFrictionlessComponents`).

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*
- *LinearSolversApplication*

The X axis is the radial direction and the Y axis is the axis of revolution. The sphere has a radius of 6.1237 *meters*, and the properties are:

| | Sphere on plane | Upper sphere | Lower sphere |
|---|---|---|---|
| Elastic modulus (E) | 1.0E+08 _Pa_ | 1.0E+08 _Pa_ | 1.0E+06 _Pa_ |
| Poisson ratio (&nu;) | 0.29 | 0.29 | 0.29 |
| Maximum load | 5.0E+05 _Pa_ | 1.0E+03 _Pa_ | - |

The load is applied in 10 steps and is proportional to t<sup>3</sup>. In the theory of *Hertz* the contact radius is proportional to the cubic root of the force, so it grows linearly.

The element is `AxisymSmallDisplacementElement2D4N`, with the constitutive law `LinearElasticAxisym2DLaw`. To activate the axisymmetric contact:

```json
"alternative_formulations" : {
    "axisymmetric" : true
}
```

The cases are computed with `python3 MainKratos.py` (add `--vtk` to write the VTK files), and the figures with `python3 plot_results.py`. The meshes are created with `create_mesh.py`.

## Results

Here `a` is the contact radius, `R` the radius of the sphere and `p0` the maximum pressure.

| Case | a/R | a / a Hertz | p0 / p0 Hertz |
|---|---|---|---|
| Sphere on plane | 0.022 | 1.033 | 0.997 |
| Sphere on plane | 0.110 | 0.986 | 1.036 |
| Sphere on plane | 0.221 | 0.983 | 1.072 |
| Two spheres | 0.010 | 1.054 | 0.979 |
| Two spheres | 0.051 | 1.002 | 1.026 |
| Two spheres | 0.103 | 1.004 | 1.054 |

The theory of *Hertz* supposes that the contact area is small with respect to the sphere. The difference in the pressure decreases with the contact area, as expected. In the first steps there are few elements in contact, and the contact radius is only known with the precision of the size of the elements.

<p align="center">
  <img src="data/convergence.png" alt="Maximum pressure." style="width: 600px;"/>
</p>

Contact pressure in the last step. Both formulations give the same solution:
<p align="center">
  <img src="data/pressure.png" alt="Contact pressure." style="width: 800px;"/>
</p>

Stresses in the axis of revolution for a/R = 0.044, compared with the analytical solution. The radial and the hoop stress must be equal there, and the maximum of the *Von Mises* stress is below the surface:
<p align="center">
  <img src="data/axis_stress.png" alt="Stresses in the axis." style="width: 600px;"/>
</p>

## References
K. L. Johnson. *Contact Mechanics*. Cambridge University Press, 1985

[Introduction to Elasticity/Hertz contact](https://en.wikiversity.org/wiki/Introduction_to_Elasticity/Hertz_contact)
