# Nonlinear analysis with a superelement

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** [branch `structural/superelements-phase8`](https://github.com/loumalouomega/Kratos/tree/structural/superelements-phase8) of the fork, the feature is not in the main repository yet

**Required applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [source](source)

## Problem definition

A flexible strip has large displacements, but the stand that holds it remains linear. Most of the degrees of
freedom are in the stand, and without superelements they are assembled and solved in each iteration. Here the stand is reduced once
to the 15 nodes that it shares with the strip, and the same small matrix is used in all the iterations.

![Model](data/model.png)

- Strip: 3 m x 0.2 m x 0.1 m, 480 elements `TotalLagrangianElement3D8N`
- Stand: cube of 0.6 m, 1728 elements `SmallDisplacementElement3D8N`, clamped at the bottom
- $E = 50$ MPa, $\nu = 0.3$
- Vertical load of 90 N at the tip of the strip, applied in 5 steps

In statics the reduction (`"type" : "guyan"`) is exact, as long as the stand is linear. With `"recovery" : {"enabled" : true}` the
displacements of the interior are calculated at the end of each step, so the stresses of the stand can be written too.

The support is inside the superelement, so the displacements are fixed in the substructure: `Stand.Support`. The global model is
written from the sub-model-part `Structure.SuperelementOutput`, which does not have the superelement itself.
See [ProjectParameters.json](source/ProjectParameters.json).

## Results

Run [MainKratos.py](source/MainKratos.py). It solves the full model and the one with the superelement, in less than a minute:

| | DOFs | Iterations | Tip displacement | Time of the solution |
|---|---|---|---|---|
| Full model | 9291 | 24 | -0.814767 m | 35.7 s |
| Superelement | 2745 | 24 | -0.814767 m | 4.7 s |

The times are for one thread and a sparse direct solver, and depend on the computer. The one of the superelement
includes the reduction. The displacements agree up to round-off: the relative difference is 5e-15 in the strip and 5e-14 in
the stand.

![Deformed shape and von Mises stress](data/deformed.png)

The VTK files are in the folder `vtk_output`. Apply the displacements to see the deformed shape ("Warp By Vector" in ParaView).
