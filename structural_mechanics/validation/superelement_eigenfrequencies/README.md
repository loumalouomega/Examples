# Eigenfrequencies with a superelement

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** [branch `structural/superelements-phase8`](https://github.com/loumalouomega/Kratos/tree/structural/superelements-phase8) of the fork, the feature is not in the main repository yet

**Required applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [source](source)

## Case specification

The outer half of a steel cantilever is reduced to a *superelement*, so only the nodes that it shares with the other half stay
in the global model. The example compares the first five frequencies with the ones of the full model, for the two reductions
that Kratos offers:

- **Guyan** (`"type" : "guyan"`): static condensation. The interior follows the interface as in statics.
- **Craig-Bampton** (`"type" : "craig_bampton"`): it also keeps the first modes of the interior with fixed interface.

With $b$ for the interface and $i$ for the interior, the displacements of the superelement are

```math
\begin{bmatrix} u_b \\ u_i \end{bmatrix} = \begin{bmatrix} I & 0 \\ -K_{ii}^{-1} K_{ib} & \Phi \end{bmatrix} \begin{bmatrix} u_b \\ q \end{bmatrix}
```

where $\Phi$ has the modes and $q$ their amplitudes. Without modes it is the Guyan reduction.

![Model](data/model.png)

- Dimensions: 4 m x 0.5 m x 0.4 m, clamped at one end
- $E = 210$ GPa, $\nu = 0.3$, $\rho = 7850$ kg/m<sup>3</sup>
- 20 x 4 x 3 elements `SmallDisplacementElement3D8N`, half of them in the superelement

The superelement is defined in the `builder_and_solver_settings` of [ProjectParameters.json](source/ProjectParameters.json):

```json
"builder_and_solver_settings" : {
    "type"                  : "superelement_block",
    "superelement_settings" : {
        "superelements" : [{
            "name"                          : "TipHalf",
            "substructure_model_part_name"  : "TipHalf",
            "model_import_settings"         : {
                "input_type"     : "mdpa",
                "input_filename" : "substructure"
            },
            "interface_sub_model_part_name" : "Interface",
            "type"                          : "craig_bampton",
            "craig_bampton"                 : {
                "number_of_modes" : 10
            }
        }]
    }
}
```

The interface nodes are in [structure.mdpa](source/structure.mdpa) and in [substructure.mdpa](source/substructure.mdpa), with the
same Ids. [full_model.mdpa](source/full_model.mdpa) is only for the comparison.

## Results

Run [MainKratos.py](source/MainKratos.py). It takes a few seconds and prints these errors with respect to the full model:

| | f<sub>1</sub> | f<sub>2</sub> | f<sub>3</sub> | f<sub>4</sub> | f<sub>5</sub> |
|---|---|---|---|---|---|
| Full model [Hz] | 22.079 | 26.956 | 133.013 | 158.747 | 186.613 |
| Guyan, error [%] | 2.69 | 2.76 | 28.98 | 28.07 | 9.41 |
| Craig-Bampton with 2 modes, error [%] | 0.0097 | 0.0115 | 0.82 | 0.94 | 9.41 |
| Craig-Bampton with 5 modes, error [%] | 0.0005 | 0.0006 | 0.056 | 0.066 | 0.075 |
| Craig-Bampton with 10 modes, error [%] | 0.0001 | 0.0001 | 0.011 | 0.013 | 0.003 |

![Largest error of the first five frequencies against the number of modes](data/convergence.png)

The frequencies of the reduced models are never below the ones of the full model, and they decrease with more modes. The error
falls in steps, because each frequency needs certain modes of the interior: the fifth one only improves with the third mode.
Therefore, compare the results with more modes to check that there are enough.
