# Rubber seal with changes of temperature

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl)

**Applications:** `StructuralMechanicsApplication`, `ConstitutiveLawsApplication`, `ContactStructuralMechanicsApplication`

**Source files:** [Rubber seal with changes of temperature](source)

## Case Specification

A rubber seal with circular section (radius 2.65 mm) is squeezed 20 % in a closed groove, and then it is heated and cooled. The sealing force depends on the temperature for two reasons: the rubber expands but the groove does not, and the stiffness of the rubber is proportional to the absolute temperature.

| Time | Load |
|---|---|
| 0 to 1 | The groove is closed at 20 °C. The displacement of each lid is 0.53 mm |
| 1 to 2 | Heating until 150 °C |
| 2 to 4 | Cooling until -40 °C |

**Materials**:
- *Rubber*: thermal Mooney-Rivlin law in plane strain (`GenericThermalHyperElasticMooneyRivlinPlaneStrain2DLaw`), with C10 = 0.8 MPa and C01 = 0.2 MPa at 20 °C, bulk modulus 100 MPa and thermal expansion 1.8e-4 1/°C. C10 and C01 are read from tables.
- *Groove*: its displacements are imposed, so that it is rigid. Its Young modulus is only used to estimate the penalty of the contact.

The parameters are illustrative.

A quarter of the section is modelled, with 532 elements `TotalLagrangianElement2D4N`. The contact is frictionless, with the augmented Lagrangian mortar formulation (`ALMContactFrictionless`).

## Results

<p align="center">
  <img src="data/seal.gif" alt="Animation" style="width: 600px;"/>
</p>

<p align="center">
  <img src="data/states.png" alt="Von Mises stress" style="width: 900px;"/>
</p>

The following figure shows the force of the rubber on each lid and on each wall. The material is elastic and there is no friction, so that the heating and the cooling give the same curve.

<p align="center">
  <img src="data/contact_forces.png" alt="Contact forces" style="width: 600px;"/>
</p>

| Temperature [°C] | Force on the lid [N/mm] | Force on the wall [N/mm] |
|---|---|---|
| -40 | 3.32 | 0.00 |
| 20 | 5.15 | 0.44 |
| 150 | 12.94 | 3.95 |

At -40 °C the seal is no longer in contact with the walls, and the force on the lid is 36 % lower than at 20 °C. With a finer mesh (1536 elements of rubber) the forces on the lid change less than 1 %.

## References

- Lubarda, V. A. (2004). Constitutive theories based on the multiplicative decomposition of deformation gradient: Thermoelasticity, elastoplasticity, and biomechanics. Applied Mechanics Reviews, 57(2), 95-108.
