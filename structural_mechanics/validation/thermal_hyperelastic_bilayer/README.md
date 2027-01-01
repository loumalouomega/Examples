# Bending of a strip with two layers by heating

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl)

**Applications:** `StructuralMechanicsApplication`, `ConstitutiveLawsApplication`

**Source files:** [Bending of a strip with two layers by heating](source)

## Problem definition

A strip with two layers of 1 mm is heated from 20 °C to 120 °C. The lower layer (active) expands much more than the upper one (passive), so that the strip bends until it almost closes a circle. One end is fixed (without preventing the change of thickness) and the length is 100 mm.

The material is the thermal Neo-Hookean law in plane stress, `GenericThermalHyperElasticNeoHookeanPlaneStress2DLaw`. The Young modulus and the thermal expansion coefficient of the active layer depend on the temperature:

| | Active layer, 20 °C | Active layer, 70 °C | Active layer, 120 °C | Passive layer |
|---|---|---|---|---|
| E [MPa] | 4 | 2 | 1 | 4 |
| ν | 0.45 | 0.45 | 0.45 | 0.45 |
| Thermal expansion [1/°C] | 3e-4 | 1e-3 | 1.2e-3 | 1e-5 |

The Young modulus is read from a table with an accessor. The thermal expansion coefficient needs only the table, because the law integrates it between the reference and the current temperature.

The mesh has 50 x 4 elements `TotalLagrangianElement2D8N`.

<img src="data/deformed_shapes.png" width="600">

## Results

The results are compared with two references:

- The equilibrium of a strip in pure bending with finite strains, which is solved numerically in `MainKratos.py`.
- The solution of Timoshenko for bimetal strips [1], with small strains and the moduli of each temperature.

<img src="data/curvature.png" width="600">

| Temperature [°C] | Angle per unit of length, Kratos [rad/mm] | Pure bending, finite strains [rad/mm] | Timoshenko [rad/mm] |
|---|---|---|---|
| 40 | 0.006433 | 0.006433 | 0.006430 |
| 60 | 0.016866 | 0.016868 | 0.016820 |
| 80 | 0.030548 | 0.030557 | 0.030302 |
| 100 | 0.045028 | 0.045049 | 0.044284 |
| 120 | 0.058755 | 0.058801 | 0.056877 |

The difference with the finite strain solution is lower than 0.1 %. With small strains it is 3 % at the final temperature.

## References

- [1] Timoshenko, S. (1925). Analysis of bi-metal thermostats. Journal of the Optical Society of America, 11(3), 233-255.
- [2] Lubarda, V. A. (2004). Constitutive theories based on the multiplicative decomposition of deformation gradient: Thermoelasticity, elastoplasticity, and biomechanics. Applied Mechanics Reviews, 57(2), 95-108.
