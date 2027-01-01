# Anisotropic friction

**Kratos version:** Development branch, with the frictional laws of the *ContactStructuralMechanicsApplication*

**Source files:** [Anisotropic friction](source)

## Case Specification

A block is pressed against a base and slides following a circle, so the slip has all the directions. The friction is orthotropic: the coefficient is 0.3 in one direction of the material, which has 30&deg; with the X axis, and 0.15 in the perpendicular one. The result is compared with the analytical solution.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*

The block has 0.1 x 0.1 x 0.01 _m_ and the base 0.3 x 0.3 x 0.02 _m_. The pressure is 1.0E+06 _Pa_ and the radius of the circle 0.02 _m_, which is completed in 144 steps. The material is linear elastic (E = 2.0E+08 _Pa_, &nu; = 0.0).

With the law `OrthotropicCoulomb` the traction is in an ellipse with the friction coefficients &mu;<sub>1</sub> and &mu;<sub>2</sub>, and the slip is normal to another ellipse, with the coefficients &nu;<sub>1</sub> and &nu;<sub>2</sub>. So the traction is proportional to (&nu;<sub>1</sub>&sup2;v<sub>1</sub>, &nu;<sub>2</sub>&sup2;v<sub>2</sub>), with v the slip in the directions of the material. Three cases are considered ([cases.json](source/cases.json)):

| Case | Law | Coefficients |
|---|---|---|
| `isotropic` | `Coulomb` | &mu; = 0.3 |
| `associated` | `OrthotropicCoulomb` | &mu; = &nu; = (0.3, 0.15) |
| `non_associated` | `OrthotropicCoulomb` | &mu; = (0.3, 0.15), &nu; = (1, 1) |

To run the cases and create the figure (with Matplotlib):

```
python3 MainKratos.py
python3 plot_results.py
```

The mesh is created with `create_mesh.py`. The `tangent_factor` of the contact process is 1.0. With 2.5E-02, the default value of previous versions, the analysis also converges, but some nodes have the traction in the direction of the slip instead of the opposite one, and the force is lower.

## Results

The friction force is in the ellipse in both orthotropic cases. In the associated case it has a different direction from the slip, up to 37&deg;, and in the other one it has the same direction. The lines are the analytical solution and the points the results of Kratos.

<p align="center">
  <img src="data/anisotropic_friction.png" alt="Friction force and its angle with the slip" style="width: 900px;"/>
</p>

The maximum error of the friction coefficient is 1.8E-04 in the isotropic case, 4.2E-04 in the associated one and 1.4E-04 in the not associated one.
