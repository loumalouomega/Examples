# Press fit

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Current head

**Source files:** [Press fit](https://github.com/KratosMultiphysics/Examples/tree/master/contact_structural_mechanics/use_cases/press_fit/source)

## Case Specification

The problem consists of the numerical simulation of a press-fit process of a block in a channel according to [1].
The geometric and material parameters are shown in the figures. It is considered Neo-Hookean compressible hyperelastic material for both components. It is possible to evaluate the behavior of the contact element in a friction contact problem with large deformation and sliding. The symmetry of the problem is used and only half of the domain is simulated.

The process is modeled by applying a non-homogeneous boundary condition u = 1000 mm in the left face of the block. The height of the block is greater than the channel, imposing to the problem an initial penetration ∆initial = 1 mm and consequently an initial contact stress. 

The first time step uses u = 0 and the program generates the normal stress necessary to the non-penetration condition, separating the bodies in contact. After this step, we employed a non-homogeneous boundary condition u = 1000 mm.  It is considered plane strain state and updated Lagrangian formulation.

Additionally a 3D setup is also evaluated, extruding 250 mm, but this one cannot be compared with any reference.

### Setup

<p align="center">
  <img src="data/setup.png" alt="Mesh1" style="width: 600px;"/>
</p>

### Mesh

#### 2D

<p align="center">
  <img src="data/mesh_2d.png" alt="Mesh1" style="width: 600px;"/>
</p>

#### 3D
	
<p align="center">
  <img src="data/mesh_3d.png" alt="Mesh1" style="width: 600px;"/>
</p>


## Results

### Literature setup (2D):

Comparing the results with the reference (slightly higher than in the reference):

<p align="center">
  <img src="data/solution_2d.png" alt="Mesh1" style="width: 600px;"/>
</p>

The frictional stress evolution is:

![](data/animation_2d.gif)

### Other frictional laws (2D):

`MainKratos_frictional_laws.py` solves the 2D setup with the laws of [frictional_laws.json](source/2D/frictional_laws.json), where the friction stress does not grow without limit with the pressure, as happens in metal forming. `plot_results.py` compares them (it needs Matplotlib):

```
python3 MainKratos_frictional_laws.py
python3 plot_results.py
```

The parameters have been chosen so all the laws are similar with low pressures: the limit of `CappedCoulomb` and `SmoothCappedCoulomb` is 30 _MPa_, and the one of `WanheimBay` 45.5 _MPa_.

<p align="center">
  <img src="data/frictional_laws_2d.png" alt="Reaction and tractions with several frictional laws" style="width: 900px;"/>
</p>

| Law | Maximum reaction [_N_] | Final reaction [_N_] |
|---|---|---|
| `Coulomb` | 3.37E+07 | 2.29E+07 |
| `CappedCoulomb` | 2.67E+07 | 1.62E+07 |
| `SmoothCappedCoulomb` | 2.43E+07 | 1.41E+07 |
| `PowerLaw` | 2.70E+07 | 1.66E+07 |
| `WanheimBay` | 3.01E+07 | 1.98E+07 |

The traction of the sliding nodes is the one of the law in all the cases: the relative error is below 1.5E-04 in 99% of the nodes and steps. The `tangent_factor` of the contact process is 1.0. With 2.5E-02, the default value of previous versions, the reaction is the same, but more steps do not converge. With 1.0 they are between 1 and 4 of 2241, depending on the law.

`Tresca` is not included. Its traction does not depend on the pressure, and when the corner of the block enters the channel the nodes which are losing the contact still have all of it, so the elements are inverted.

### Custom setup (3D):

The reaction in the base support most wetern points is:

<p align="center">
  <img src="data/solution_3d.png" alt="Mesh1" style="width: 600px;"/>
</p>


The frictional stress evolution is:

![](data/animation_3d.gif)

## References

- [Fischer, Kathrin A.,Wriggers, Peter] Mortar based frictional contact formulation for higher order interpolations using the moving friction cone
- [A.P.C. Dias] High-order mortar-based element applied to nonlinear analysis of structural contact mechanics
