# Double arch benchmark

**Author:** Vicente Mataix Ferrándiz

**Kratos version:** Development branch. **Expected 5.3**

**Source files:** [Double  Arch](https://github.com/KratosMultiphysics/Examples/tree/master/contact_structural_mechanics/validation/double_arch/source)

## Case Specification

In this test case, we will consider the crushing of a hyper-elastic bi-material half-ring on a hyper-elastic base. This test makes it possible to take into account large displacements, large deformations and large landslides coupled to contact / non-contact transitions.

The reference solutions have been taken from  *G. Drouet*. (2015) and *K.Poulios & Y.Renard* (2015). 

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*

The problem geometry as well as the boundary conditions are sketched below. 
<p align="center">
  <img src="data/double_arch_geometry.png" alt="Double arch benchmark geometry." style="width: 600px;"/>
</p>

We consider a hyper-elastic half-ring composed of two materials (external 190mm and inner 170mm diameters) and a hyper-elastic base of length 250mm and height 50mm, see Figure. A vertical displacement of -90mm is imposed at each end of the half-ring and the base of the base is recessed. Two variables of interest are considered mainly: the displacement of the middle of the half-ring as a function of the loading pitch (60 steps of loading from the contact is used, ie about 1.16 mm per loading step) and the contact pressure.

On the other hand, an hyper elastic Neo-Hookean constitutive law is considered in both materials. The structure characteristic parameters are for the first ring:

- Elastic modulus (E):   3.0E+08 _Pa_
- Poisson ratio (&nu;): 0.3 
And for the second:
- Elastic modulus (E):   1.0E+09 _Pa_
- Poisson ratio (&nu;): 0.3
For the support material:
- Elastic modulus (E):  1.0E+11 _Pa_
- Poisson ratio (&nu;): 0.3

The time step is *0.0005* seconds, while the total simulation time is *0.2* seconds. With an increment of the imposed displacement wual to *0.4t*. For the frictional case the friction coefficient considered is 0.5.

## Results

### Frictionless

The problem stated above has been solved using an unstructured mesh of tetrahedron. The resulting deformation can be seen in the following image.

- Structured (hexa) mesh:

<p align="center">
  <img src="data/result.gif" alt="Solution" style="width: 600px;"/>
</p>

- Unstructured (tetra) mesh:

<p align="center">
  <img src="data/result_tetra.gif" alt="Solution" style="width: 600px;"/>
</p>

As well as the comparation with the reference solution (we have a deviation from the reference solution for the last steps, where we have a larger deformation and finally a stabilization of the deformation):

<p align="center">
  <img src="data/solution_frictionless.png" alt="Vertical  displacement comparison." style="width: 600px;"/>
</p>

### Frictional

The solution for the frictional case can be seen in the following animation, and the compared solution with the literature references.

<p align="center">
  <img src="data/result_frictional.gif" alt="Solution" style="width: 600px;"/>
</p>

<p align="center">
  <img src="data/solution_frictional.png" alt="Vertical  displacement comparison." style="width: 600px;"/>
</p>

### Uzawa loop

`ProjectParameters_uzawa.json` and `ProjectParameters_uzawa_frictional.json` solve the structured mesh with the penalty formulation and the Uzawa loop (`uzawa_settings`) instead of the ALM. The problem has displacement DoFs only. The time step is *0.0025* seconds, and the simulation time is *0.175* and *0.14* seconds respectively. To run them, replace the name of the file in `MainKratos.py`.

<p align="center">
  <img src="data/solution_uzawa.png" alt="Displacement of the centre of the ring and reaction, with the ALM and with the Uzawa loop" style="width: 800px;"/>
</p>

Comparison with the ALM, with the same mesh and time step:

| | Steps | Steps not converged | Newton iterations |
|---|---|---|---|
| Frictionless, ALM | 70 | 0 | 224 |
| Frictionless, Uzawa loop | 70 | 0 | 682 |
| Frictional, ALM | 56 | 18 | 523 |
| Frictional, Uzawa loop | 56 | 0 | 760 |

- **Accuracy:** the vertical displacement of the centre of the ring differs less than 0.35 *mm* without friction (the displacement goes from -3.4 to 60.6 *mm*) and 0.19 *mm* with friction. The reaction differs less than 0.9% of the maximum without friction, and less than 0.3% with friction.
- **Cost:** without friction the ALM is the best option. It needs a third of the iterations. With friction the Uzawa loop needs more iterations too, but all the steps converge.
- **Settings of the ALM with friction:** `tangent_factor` and `slip_augmentation_coefficient` equal to 1, with a maximum of 20 iterations.
- **Penalty:** the facets are small (the units are meters), and the pressure of each facet is proportional to its area, so the loop needs a high `stiffness_factor` (1e4). With lower values (1e1 with `adaptive_penalty`, or 1e3) a Newton iteration inverts some elements during the simulation and the solution is lost.
- **Limit:** with friction the Uzawa loop does not converge at t = 0.1475, and after this step the solution is lost. The ALM arrives to t = 0.175, with 22 of the 70 steps not converged. For this reason the simulation time of this case is *0.14* seconds.

## References
*G. Drouet*. Méthode locale de type mortar pour le contact dans le cas de maillages incompatibles de degré élevé. DOCTORAT DE L’UNIVERSITÉ DE TOULOUSE, 2015. [https://tel.archives-ouvertes.fr/tel-01356080/document](https://tel.archives-ouvertes.fr/tel-01356080/document)

 *K. Poulios and Y. Renard*. An unconstrained integral approximation of large sliding frictional contact between deformable solids. Computers & Structures, 153 :75–90, 2015.[http://www.sciencedirect.com/science/article/pii/S0045794915000656?via%3Dihub](http://www.sciencedirect.com/science/article/pii/S0045794915000656?via%3Dihub)
