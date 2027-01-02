# Transient analysis with a superelement imported from Nastran DMIG

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** [branch `structural/superelements-phase8`](https://github.com/loumalouomega/Kratos/tree/structural/superelements-phase8) of the fork, the feature is not in the main repository yet

**Required applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [source](source)

## Problem definition

Sometimes a part of a structure is only available as reduced matrices, for example because a supplier does not share the
model. This example uses a deck that comes as a file with DMIG entries, the format of Nastran for matrices. Only the two columns of
the portal frame have a mesh.

![Model](data/model.png)

- Columns: 0.3 m x 0.3 m x 3 m, clamped at the bottom. Deck: 4.2 m x 0.3 m x 0.3 m
- $E = 210$ GPa, $\nu = 0.3$, $\rho = 7850$ kg/m<sup>3</sup>
- A load of 30 kN, inclined 45° between the directions $x$ and $-z$, acts on the deck from the first instant, at 1.2 m from its end
- Bossak scheme, 200 steps of 0.5 ms

[MainKratos.py](source/MainKratos.py) does both parts of the work:

1. **Reduction.** With [ProjectParameters_reduction.json](source/ProjectParameters_reduction.json) the mesh of the deck is reduced to the
   18 interface nodes and 10 modes (Craig-Bampton). `superelement_io.WriteDMIG` writes the matrices to `deck.pch`.
2. **Import.** With [ProjectParameters.json](source/ProjectParameters.json) the analysis reads `deck.pch`:

```json
"superelements" : [{
    "name"         : "Deck",
    "type"         : "imported",
    "imported"     : {
        "format"    : "dmig",
        "file"      : "deck.pch",
        "stiffness" : "KAAX",
        "mass"      : "MAAX",
        "load"      : "PAX"
    },
    "load_factors" : ["1.0"]
}]
```

The load is part of the file, in the matrix `PAX`. The expression in `load_factors` scales it in time. The interface nodes have the
same Ids in the file and in the model. Use `grid_to_node_map` if they are different.

For a file from another program, take into account that Kratos has no units: the matrices must be consistent with the model, or be
scaled with `length_scale` and `mass_scale`. The mass in a DMIG file does not include `WTMASS`.

## Results

The vertical displacement at the top of the first column, on the interface:

![Vertical displacement at the top of the first column](data/history.png)

The relative differences of the displacements of this node over the whole analysis are:

| | Difference |
|---|---|
| Imported deck against the same reduction without the file | 5e-12 |
| Imported deck against the full model | 3e-4 |
| Static condensation (Guyan) against the full model | 2e-2 |

The digits of the file, 16 characters per number, are enough. The modes are needed to follow the vibration of the deck: the static
condensation has a similar horizontal displacement, which is much larger and dominates the difference in the table, but
the vertical one is clearly different.

The script also runs the full model and the static condensation for the comparison. It takes about a minute, and writes the
displacements to `history.csv`.
