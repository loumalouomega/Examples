# Inflation of an artery with two layers

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl)

**Applications:** `StructuralMechanicsApplication`, `ConstitutiveLawsApplication`

**Source files:** [Inflation of an artery with two layers](source)

## Problem definition

An artery with two layers (media and adventitia) is stretched 1.7 times in the axial direction, and then inflated until 160 mmHg (21.33 kPa). Each layer has two families of collagen fibres, which are represented with the Holzapfel-Gasser-Ogden potential (`GenericHyperElasticHGO3DLaw`). The geometry and the parameters are the ones of the rabbit carotid artery of [1]:

| | Media | Adventitia |
|---|---|---|
| Thickness [mm] | 0.26 | 0.13 |
| c [kPa] (`C10` = c / 2) | 3.0 | 0.3 |
| k1 [kPa] (`HGO_K1`) | 2.3632 | 0.5620 |
| k2 (`HGO_K2`) | 0.8393 | 0.7112 |
| Angle of the fibres with the circumference | 29° | 62° |

The inner radius is 0.71 mm and the bulk modulus is 10000 kPa. The residual stresses are not considered.

Only a quarter of the section is modelled, with 144 elements `TotalLagrangianElement3D20N`. The directions of the fibres are defined in the local axes of the elements (radial, axial and circumferential), which are computed with the `set_cylindrical_local_axes_process`.

<img src="data/section.png" width="700">

## Results

The reference is the radial equilibrium of an incompressible tube, which is integrated numerically in `MainKratos.py`. The figure shows the inner radius for each pressure, and the hoop stress in the wall for the final pressure. The stress decreases rapidly from the inner surface, and it is discontinuous between the layers.

<img src="data/artery.png" width="900">

| Pressure [mmHg] | Inner radius [mm] | Reference [mm] |
|---|---|---|
| 0 | 0.47799 | 0.47788 |
| 40 | 1.07278 | 1.07231 |
| 80 | 1.16497 | 1.16450 |
| 120 | 1.20874 | 1.20826 |
| 160 | 1.23660 | 1.23610 |

The difference is 0.04 % for the final pressure. It comes mainly from the local axes, which are constant in each element: with 8 elements in the quarter, instead of 16, the difference is 0.19 %.

## References

- [1] Holzapfel, G. A., Gasser, T. C., Ogden, R. W. (2000). A new constitutive framework for arterial wall mechanics and a comparative study of material models. Journal of Elasticity, 61, 1-48.
