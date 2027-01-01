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

#### Uzawa loop

`ProjectParameters_uzawa.json` solves the 2D setup with `PenaltyContactFrictional` and the Uzawa loop (`uzawa_settings`) instead of the ALM. The problem has displacement DoFs only, and it can be solved with a constant time step of 0.01 (130 steps). To run it, replace the name of the file in `MainKratos.py`.

<p align="center">
  <img src="data/solution_2d_uzawa.png" alt="Horizontal reaction with the ALM and with the Uzawa loop" style="width: 600px;"/>
</p>

| | Steps | Steps not converged | Newton iterations | Maximum reaction |
|---|---|---|---|---|
| ALM, time steps of `ProjectParameters.json` | 2241 | 4 | 12579 | 33.66 *MN/m* |
| Uzawa loop | 130 | 3 | 1822 | 33.65 *MN/m* |

- The ALM results are computed with `tangent_factor` and `slip_augmentation_coefficient` equal to 1. With the values of `ProjectParameters.json` an element is inverted at t = 0.095, and with these ones and a time step of 0.01 it is inverted at t = 0.39.
- While the block slides before entering in the channel the reaction must be &mu;N = 0.305 *MN/m*. The Uzawa loop gives this value, but the ALM gives a lower one (0.06 *MN/m* at t = 0.1) up to t = 0.3.
- The 3 steps that do not converge in the Uzawa loop are t = 0.47, 0.50 and 0.53, while the block enters in the channel. The penetration is lower than the tolerance, but the relative change of the multiplier stays at 2-6e-3, with a tolerance of 1e-4. With a time step of 0.02 an element is inverted at t = 0.58.
- This is the coarse mesh, `press_fit.mdpa`.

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
