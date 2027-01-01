# Cattaneo-Mindlin: frictional contact with a cyclic tangential load

**Kratos version:** It needs `uzawa_settings` and `active_set_anti_cycling` in the `contact_settings` of the *ContactStructuralMechanicsApplication*

**Source files:** [Cattaneo-Mindlin](https://github.com/KratosMultiphysics/Examples/tree/master/contact_structural_mechanics/validation/cattaneo_mindlin/source)

## Case Specification

A cylinder is pressed against a block of the same material, in plane strain. Then, with the normal force constant, it is moved in the tangential direction, and finally the direction is reversed up to the opposite displacement. The tangential force is always lower than the friction limit, so the contact zone has a stick zone in the centre and slip in the edges. In the unloading the slip of the first load is frozen in a part of the contact zone, so the solution depends on the history of the load.

The problem has analytical solution for the normal and the tangential tractions [1-4], so it validates the friction node by node, not only the resultant forces.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ConstitutiveLawsApplication*
- *ContactStructuralMechanicsApplication*

| | |
|---|---|
| Radius of the cylinder | 50 *mm* |
| Elastic modulus (E) | 70000 *MPa* |
| Poisson ratio (&nu;) | 0.3 |
| Friction coefficient (&mu;) | 0.5 |
| Displacement of the top of the cylinder | Vertical: -0.035 *mm*, from t = 0 to 1. Horizontal: up to 0.018 *mm* (t = 2) and back to -0.018 *mm* (t = 4) |

The mesh has 3155 nodes and it does not match in the interface: the size of the elements in the contact zone is 0.1 *mm* in the cylinder (slave) and 0.08 *mm* in the block. The half-width of the contact is *a* = 0.97 *mm*. Only a part of the cylinder is modelled, 40x20 *mm* as the block, which are much larger than the contact zone. The mesh is created with `generate_mesh.py`.

There are two setups:

- `ProjectParameters.json`: `PenaltyContactFrictional` with the Uzawa loop (augmented Lagrangian with displacement DoFs only), with Nesterov acceleration.
- `ProjectParameters_alm.json`: `ALMContactFrictional`, with the Lagrange multipliers as DoFs. It uses `tangent_factor` and `slip_augmentation_coefficient` equal to 1, as with the default values 30 of the 40 steps do not converge (the solution at the maximum load is the same).

```bash
python3 MainKratos.py                            # Uzawa loop
python3 MainKratos.py ProjectParameters_alm.json # ALM
python3 plot_results.py uzawa                    # Needs matplotlib
```

At the end `MainKratos.py` prints the comparison of each step with the analytical solution, computed with the resultant forces P and Q of the step, taken from the reactions.

## Results

Tractions over the block. The Kratos results are the multipliers in the nodes of the cylinder:

<p align="center">
  <img src="data/tractions.png" alt="Normal and tangent tractions compared with the analytical solution" style="width: 1000px;"/>
</p>

Error of the tractions (L2 norm in the nodes, relative to *p* for the normal traction and to *&mu;p* for the tangent one):

| | Normal, Q = 0.67&mu;P | Tangent, Q = 0.67&mu;P | Tangent, unloaded | Tangent, Q = -0.67&mu;P | Newton iterations | Steps not converged |
|---|---|---|---|---|---|---|
| Uzawa loop | 0.5% | 1.4% | 2.2% | 1.4% | 622 | 0 of 40 |
| ALM | 0.4% | 1.4% | 2.2% | 1.4% | 396 | 8 of 40 |

- Both formulations give the same solution. The Uzawa loop needs more iterations, but all the steps converge. In the steps of the ALM that do not converge the active set oscillates until `max_iteration`, which has little effect in the tractions of this case.
- The largest error of the tangent traction is 5%, in the first step of the tangential load, when the slip zone is smaller than one element.
- With elements of double size the errors at the maximum load are 3.5% (normal) and 3.7% (tangent). With half of the size they are 1.0% and 1.8%, they do not decrease any more. The analytical solution is for a half-plane with an infinitesimal contact zone, and here the domain is finite and the slip zones have an edge inside of an element.

### Options of the Uzawa loop

The result at the maximum load is the same with all of these:

| | Newton iterations | Steps not converged |
|---|---|---|
| `ProjectParameters.json` | 622 | 0 |
| Without `"acceleration" : "nesterov"` | 703 | 0 |
| With `"inexact_inner_solve" : true` | 596 | 0 |
| With `"adaptive_penalty" : true` | 590 | 2 |

`tangent_factor` is the ratio between the tangent and the normal penalty, and it is important here: with 1.0 instead of 0.1, 27 of the 40 steps do not converge and the result is wrong.

## References

1. C. Cattaneo. *Sul contatto di due corpi elastici: distribuzione locale degli sforzi*. Rendiconti dell'Accademia Nazionale dei Lincei, 27, 1938
2. R.D. Mindlin. *Compliance of elastic bodies in contact*. Journal of Applied Mechanics, 16, 1949
3. R.D. Mindlin, H. Deresiewicz. *Elastic spheres in contact under varying oblique forces*. Journal of Applied Mechanics, 20, 1953
4. K.L. Johnson. *Contact Mechanics*. Cambridge University Press, 1985
