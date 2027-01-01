# Disc Spring Snap-Through (Axisymmetric Elements)

**Author:** Generated with Claude Code

**Kratos version:** 10.4, branch [work/relaxed-cori-qrw9bm](https://github.com/loumalouomega/Kratos/tree/work/relaxed-cori-qrw9bm). Some of the features used here are only in that branch

**Applications:** `StructuralMechanicsApplication`, `LinearSolversApplication`

**Source files:** [Disc Spring Snap-Through (Axisymmetric Elements)](source)

## Case specification

A conical disc spring (Belleville washer) is flattened and turned inside out. It is supported at its lower outer corner and loaded at its upper inner corner. Its height is larger than 1.41 times the thickness, so the load decreases after a limit point, and here it even becomes negative.

| | |
|---|---|
| Outer and inner diameter | 100, 50 mm |
| Thickness | 1 mm |
| Free height of the cone | 3 mm |
| Young's modulus | 206000 MPa |
| Poisson's ratio | 0.3 |

The cross-section has 20 x 2 quadratic elements. There are two variants, `AxisymTotalLagrangianElement2D8N` and `AxisymUpdatedLagrangianElement2D8N`. The load is an `AxisymPointLoadCondition2D1N`, a force per length of the **deformed** circumference, and the path is followed with the arc-length strategy.

It tests the axisymmetric Lagrangian elements, the axisymmetric load, and the stress of the Updated Lagrangian elements with a small strain law.

### Formulas

Almen and László [1] consider that the cross-section rotates without deforming:

F = 4 E t<sup>4</sup> / ((1 - ν²) K<sub>1</sub> D<sub>e</sub>²) · s/t · [(h/t - s/t) (h/t - s/(2t)) + 1]

The formula of Curti and Orlando is the same without the factor 1 - ν² [2].

## Results

<img src="data/load_deflection.png" width="560">

_Load against the deflection of the loaded corner_

<img src="data/deformed_sections.png" width="650">

_Cross-section. The vertical scale is enlarged 3 times_

| | Upper limit load [N] | Lower limit load [N] |
|---|---|---|
| Total Lagrangian | 756.81 | -24.05 |
| Updated Lagrangian | 756.81 | -24.05 |
| Almen-László | 855.83 | -73.36 |
| Curti-Orlando | 778.80 | -66.75 |

- Both elements give the same loads, with a relative difference smaller than 10<sup>-8</sup>.
- The upper limit load is 2.8% below the formula of Curti and Orlando and 11.6% below the one of Almen and László. Near the lower limit point the difference is about 43 N, because the section does bend in the finite element model.
- A mesh of 60 x 4 elements gives 756.81 N and -24.07 N, so the differences with the formulas do not come from the mesh.

## Running the example

From the `source` folder, `python3 MainKratos.py` runs all the variants, prints the tables and writes the results in CSV and VTK files. It is also a test: it stops with an error if both elements are not equal (relative tolerance of 10<sup>-6</sup>), or the upper limit load differs by more than 4% from the formula of Curti and Orlando. `generate_mesh.py` writes the meshes again.

## References

[1] J.O. Almen, A. László. The uniform-section disk spring. _Transactions of the ASME_, 1936, vol. 58, pp. 305-314.

[2] The formula of Curti and Orlando is described in [this article on coned disc springs (2017)](https://mae.osu.edu/media/document/2021-03-02/mmt_coned_springs_mastricola_2017.pdf).
