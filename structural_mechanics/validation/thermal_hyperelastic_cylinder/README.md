# Thick hyperelastic cylinder with a temperature gradient

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl)

**Applications:** `StructuralMechanicsApplication`, `ConstitutiveLawsApplication`, `ConvectionDiffusionApplication`

**Source files:** [Thick hyperelastic cylinder with a temperature gradient](source)

## Problem definition

A thick rubber cylinder (inner radius 10 mm and outer radius 20 mm) is heated in its inner surface from 20 °C to 420 °C, while the outer surface remains at 20 °C. The axial displacement is prevented (plane strain), and there are no loads. The temperature range is not realistic for rubber, it is chosen to have large thermal strains.

The heat conduction and the mechanical problem are solved with the `ThermoMechanicallyCoupled` solver. The material is the thermal Neo-Hookean law `GenericThermalHyperElasticNeoHookeanPlaneStrain2DLaw`, which is based on the multiplicative decomposition of the deformation gradient of [1]:

| E [MPa] | ν | Thermal expansion [1/°C] | Reference temperature [°C] |
|---|---|---|---|
| 2 | 0.4 | 6e-4 | 20 |

A quarter of the section is modelled, with 40 x 48 elements `TotalLagrangianElement2D4N`.

<img src="data/temperature.png" width="550">

## Results

The reference is the radial equilibrium with finite strains, which is solved numerically in `MainKratos.py`. The classical solution with small strains [2] is included to show the effect of the large strains.

<img src="data/hoop_stress.png" width="600">

| Mesh | Deformed inner radius [mm] | Deformed outer radius [mm] |
|---|---|---|
| 20 x 24 | 11.56205 | 22.77439 |
| 40 x 48 | 11.55606 | 22.76955 |
| Reference | 11.55396 | 22.76783 |

The error is divided by four when the size of the elements is halved.

## References

- [1] Lubarda, V. A. (2004). Constitutive theories based on the multiplicative decomposition of deformation gradient: Thermoelasticity, elastoplasticity, and biomechanics. Applied Mechanics Reviews, 57(2), 95-108.
- [2] Timoshenko, S. P., Goodier, J. N. (1970). Theory of Elasticity. McGraw-Hill.
