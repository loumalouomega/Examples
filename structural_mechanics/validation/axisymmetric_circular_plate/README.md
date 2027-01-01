# Axisymmetric circular plate with large deflections

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Current head

**Source files:** [Axisymmetric circular plate with large deflections](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics/validation/axisymmetric_circular_plate/source)

## Case Specification

A clamped circular plate with a uniform pressure is solved with the three axisymmetric formulations: small displacement, total Lagrangian and updated Lagrangian (8 nodes quadrilaterals).

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *LinearSolversApplication*

- Radius: 1 _m_, thickness: 0.02 _m_. The edge can't move.
- Elastic modulus (E): 2.1E+11 _Pa_
- Poisson ratio (&nu;): 0.3
- Pressure: 1.0E+06 _Pa_ in 10 steps

When the deflection is similar to the thickness, the membrane forces can't be neglected. The bending and the membrane stiffness depend on the hoop strain and, in the geometrically non-linear elements, on the hoop component of the geometric stiffness.

The solutions are compared with the plate theory, in `reference_solution.py`:
- Small displacement: theory of *Kirchhoff*, w = q a<sup>4</sup> / (64 D).
- Total and updated Lagrangian: equations of *von Kármán*, solved with finite differences. The usual approximation w (1 + 0.488 w<sup>2</sup> / h<sup>2</sup>) = q a<sup>4</sup> / (64 D) is not used, because it gives a deflection 5% higher in this case.

The case is computed with `python3 MainKratos.py` (add `--vtk` to write the VTK files), and the figure with `python3 plot_results.py`. The mesh is created with `create_mesh.py`.

## Results

Deflection of the center divided by the thickness:

| Pressure | Small displacement | Kirchhoff | Total Lagrangian | Updated Lagrangian | von Kármán |
|---|---|---|---|---|---|
| 0.1 _MPa_ | 0.5073 | 0.5078 | 0.4553 | 0.4553 | 0.4558 |
| 0.5 _MPa_ | 2.5365 | 2.5391 | 1.2957 | 1.2955 | 1.2969 |
| 1.0 _MPa_ | 5.0730 | 5.0781 | 1.7787 | 1.7779 | 1.7801 |

The maximum difference with the plate theory is 0.12%.

<p align="center">
  <img src="data/deflection.png" alt="Deflection of the center." style="width: 600px;"/>
</p>

## References
S. P. Timoshenko, S. Woinowsky-Krieger. *Theory of Plates and Shells*. McGraw-Hill, 1959
