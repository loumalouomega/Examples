# Axisymmetric thick-walled cylinder in large strains

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Current head

**Source files:** [Axisymmetric thick-walled cylinder in large strains](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics/validation/axisymmetric_thick_cylinder/source)

## Case Specification

A thick-walled cylinder with internal pressure is solved in large strains. The axisymmetric elements are compared with the equivalent 3D ones, with the same material:

| | Axisymmetric | 3D |
|---|---|---|
| Total Lagrangian | `AxisymTotalLagrangianElement2D9N` | `TotalLagrangianElement3D27N` |
| Updated Lagrangian | `AxisymUpdatedLagrangianElement2D9N` | `UpdatedLagrangianElement3D27N` |
| Pressure | `AxisymLineLoadCondition2D3N` | `SurfaceLoadCondition3D9N` |
| Constitutive law | `LinearElasticAxisym2DLaw` | `LinearElastic3DLaw` |

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *LinearSolversApplication*

- Inner radius: 1 _m_, outer radius: 2 _m_. The axial displacement is fixed (plane strain).
- Elastic modulus (E): 1.0E+06 _Pa_
- Poisson ratio (&nu;): 0.3
- Internal pressure: 1.0E+05 _Pa_ in 10 steps. It is applied in the deformed configuration.

In 3D a quarter of the cylinder is modelled. There are 12 elements in the thickness in both cases.

The linear elastic law computes the stress from the Green-Lagrange strain. It is the second Piola-Kirchhoff stress in the total Lagrangian elements, and it is taken as the Cauchy stress in the updated Lagrangian ones. These are different materials in large strains, so **the two formulations must not give the same solution**. Each of them is compared with its own 3D element.

Additionally, `reference_solution.py` solves the radial equilibrium of the total Lagrangian case as an ordinary differential equation, with the shooting method. It is independent of the finite element solution.

The cases are computed with `python3 MainKratos.py` (add `--vtk` to write the VTK files), and the figures with `python3 plot_results.py`. The meshes are created with `create_mesh.py`.

## Results

| | Displacement of the inner surface | Difference with 3D | Difference with the semi-analytical solution |
|---|---|---|---|
| Total Lagrangian | 0.212614 _m_ | 0.001% | -0.002% |
| Updated Lagrangian | 0.243627 _m_ | 0.001% | - |

The stresses of the axisymmetric and the 3D elements are also the same (the maximum difference is 0.001% of the pressure). The maximum difference with the semi-analytical solution is a 1.4% of the pressure, next to the inner surface, and it decreases with the size of the elements (4.0% with 6 elements in the thickness).

<p align="center">
  <img src="data/displacement.png" alt="Displacement of the inner surface." style="width: 600px;"/>
</p>

<p align="center">
  <img src="data/stress.png" alt="Stresses in the thickness." style="width: 800px;"/>
</p>

## References
R. W. Ogden. *Non-linear Elastic Deformations*. Dover Publications, 1997
