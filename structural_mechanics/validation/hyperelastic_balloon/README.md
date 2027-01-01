# Inflation of a hyperelastic balloon

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl)

**Applications:** `StructuralMechanicsApplication`, `ConstitutiveLawsApplication`

**Source files:** [Inflation of a hyperelastic balloon](source)

## Problem definition

A spherical rubber balloon is inflated until its inner radius is six times the initial one. The inner radius is 10 mm and the wall is 1 mm thick. The pressure has a maximum and then decreases, so the displacement of the inner surface is imposed and the pressure is obtained from the reactions.

The problem is solved with six potentials, which are selected with the key `potential` of the `HyperElasticFactory`. All of them have the same initial shear modulus (0.4225 MPa) and a bulk modulus of 10000 MPa:

| Potential | Parameters (moduli in MPa) |
|---|---|
| `NeoHookeanDecoupled` | C10 = 0.21125 |
| `MooneyRivlin` | C10 = 0.18484, C01 = 0.02641 |
| `Yeoh` | C10 = 0.21125, C20 = -0.002, C30 = 0.00004 |
| `Gent` | Shear modulus 0.4225, Jm = 80 |
| `ArrudaBoyce` | Initial shear modulus 0.4225, locking stretch 5 |
| `Ogden` | mu = (0.4095, 0.003, 0.01), alpha = (1.3, 5, -2) |

The Ogden parameters are the ones of [1] for vulcanised rubber, written for the strain energy of Kratos, where the initial shear modulus is the sum of `OGDEN_MU`. The other parameters are only illustrative.

The mesh has 48 axisymmetric quadratic elements (`AxisymTotalLagrangianElement2D8N`).

## Results

The reference is the exact solution of the incompressible sphere, where W is the strain energy for the equibiaxial stretch λ, and the limits are the stretches of the outer and the inner surfaces:

p = ∫ W'(λ) / (λ³ - 1) dλ

<img src="data/pressure.png" width="700">

| Potential | First maximum of the pressure [MPa] | Stretch at the maximum | Maximum difference with the exact solution |
|---|---|---|---|
| `NeoHookeanDecoupled` | 0.0498 | 1.44 | 1.26 % |
| `MooneyRivlin` | 0.0566 | 1.61 | 1.25 % |
| `Yeoh` | 0.0489 | 1.41 | 1.26 % |
| `Gent` | 0.0506 | 1.44 | 1.83 % |
| `ArrudaBoyce` | 0.0503 | 1.44 | 1.26 % |
| `Ogden` | 0.0523 | 1.41 | 1.25 % |

The bulk modulus must be large. With 1000 MPa the difference of the Gent potential is 13 % at the end, when the chains are close to their limit and the pressure is very sensitive to the volume change.

## References

- [1] Ogden, R. W. (1972). Large deformation isotropic elasticity - on the correlation of theory and experiment for incompressible rubberlike solids. Proceedings of the Royal Society of London A, 326, 565-584.
- [2] Holzapfel, G. A. (2000). Nonlinear Solid Mechanics. A Continuum Approach for Engineering. Wiley.
