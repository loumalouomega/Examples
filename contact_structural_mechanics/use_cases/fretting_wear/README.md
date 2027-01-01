# Fretting wear

**Kratos version:** Development branch, with the frictional laws of the *ContactStructuralMechanicsApplication*

**Source files:** [Fretting wear](source)

## Case Specification

A cylindrical pad is pressed against a flat specimen, and then it oscillates horizontally with a small amplitude. The friction coefficient grows with the frictional work, as the surfaces degrade, and the wear depth is computed with the law of Archard.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*

- Radius of the pad: 10 _mm_. The model includes a height of 1 _mm_ of each body, in plane strain
- Elastic modulus (E): 2.1E+11 _Pa_
- Poisson ratio (&nu;): 0.3
- Indentation: 2.5 _&mu;m_, which gives a normal force of 169 _kN/m_
- Oscillation: 10 cycles with an amplitude of 10 _&mu;m_ and 40 steps by cycle
- Law: `WearCoulomb`. The friction coefficient goes from 0.3 to 0.6, with a critical work of 5.0E+04 _J/m&sup2;_. The wear coefficient is 1.0E-13 _1/Pa_

The elements of both contact surfaces have 10 _&mu;m_. The slip of one step must be small compared with them. The pairs of contact are searched once by step, and with large increments a part of the surface is not integrated, and the pressure has peaks. The `tangent_factor` of the contact process is 1.0 (2.5E-02 was the default value in previous versions).

To run the case and create the figure (with Matplotlib):

```
python3 MainKratos.py
python3 plot_results.py
```

The mesh is created with `create_mesh.py`.

## Results

<p align="center">
  <img src="data/fretting_wear.png" alt="Fretting loops, friction, pressure and wear depth" style="width: 900px;"/>
</p>

The loops grow with the friction coefficient, and the slip decreases, as a larger part of the displacement is elastic. The following checks are done by `plot_results.py`:

- The maximum pressure after the normal loading is 793 _MPa_, and the one of Hertz with the same force 787 _MPa_
- The area of each loop (work of the tangential force) is equal to the frictional work of the contact within 1.5%
- The relation between the wear depth h and the frictional work W of a node has an analytical expression, h = k W<sub>c</sub>/&mu;<sub>w</sub> ln((&mu;<sub>w</sub> exp(W/W<sub>c</sub>) - &mu;<sub>w</sub> + &mu;<sub>0</sub>)/&mu;<sub>0</sub>). The maximum difference is 0.3%

The wear depth is a result: it does not modify the geometry. This is a good approximation here, as it is 26 _nm_ after 10 cycles and the indentation is 2500 _nm_. The properties of the law are illustrative, they do not correspond to a given material.

## References

- J. F. Archard. Contact and rubbing of flat surfaces. *Journal of Applied Physics*, 24, 981-988, 1953.
- K. L. Johnson. *Contact Mechanics*. Cambridge University Press, 1985.
