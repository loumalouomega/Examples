# Example of coupled thermo-mechanical calculation

**Author:** Alejandro Cornejo Velázquez

**Kratos version:** Current Head

**Source files:** [ThermoMechanical test](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics/use_cases/thermo_mechanical_coupling/source)

## Problem definition

The problem consists on a ThermoMechanical test.  In this case, an Eulerian convection-diffusion calcuation is performed and then a Lagrangian structural calculation is conducted. In this case, the temperature increment induces thermal strains (expansion in this case) and the material properties of the structural calculation are also affected (young modulus in this case).

- The simple mesh:

<img src="data/mesh.png" width="600">

- The result at t=0:

<img src="data/t_0.png" width="600">

- The result at t=100:

<img src="data/t_100.png" width="600">

- The result at t=200:

<img src="data/t_200.png" width="600">

## Results

The whole animation:

<img src="data/video_1.gif" width="600">

## Variation with finite strains

**Source files:** [Variation with a thermal hyperelastic law](source_hyperelastic)

It requires the generic hyperelastic laws of the `ConstitutiveLawsApplication`, for the moment only in the branch [work/zen-archimedes-1myrkl](https://github.com/loumalouomega/Kratos/tree/work/zen-archimedes-1myrkl).

The same geometry is solved as a soft body with large displacements. The differences with the previous case are:

- The elements are `TotalLagrangianElement2D3N`, and the material is the thermal Neo-Hookean law in plane strain, selected with the key `"thermal" : true` of the `HyperElasticFactory`.
- The Young modulus is 1.9 MPa at the initial temperature (25.2 °C) and decreases linearly until 0.8 MPa at 300 °C. The thermal expansion coefficient is 8e-4 1/°C.
- The heat flux is ten times lower, the initial temperature is the reference temperature, and there is no self weight.

The maximum temperature is 257 °C, and the maximum vertical displacement is 2.9 m, for a length of 17 m:

<img src="data/hyperelastic.gif" width="700">
