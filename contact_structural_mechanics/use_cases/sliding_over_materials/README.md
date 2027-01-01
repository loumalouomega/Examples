# Block sliding over two materials

**Kratos version:** Development branch, with the friction between materials (`tribology`) of the *ContactStructuralMechanicsApplication*

**Source files:** [Block sliding over two materials](source)

## Case Specification

A polymer block is pressed against a strip and slides over it. The first half of the strip is steel, with a lubricated zone, and the second half is aluminium. There is only one contact pair: the friction is defined for each pair of materials in [Tribology.json](source/Tribology.json), and each node of the block takes the one of the material which is below it.

The following applications of Kratos are used:
- *StructuralMechanicsApplication*
- *ContactStructuralMechanicsApplication*

| Pair | Friction coefficient |
|---|---|
| Steel - polymer | 0.2 |
| Lubricated steel - polymer | 0.05, in the nodes of the sub model part `OilZone` |
| Aluminium - polymer | 0.3 f(s) g(X) |

In the last one, f is a table of the accumulated slip s of the block, from 1.0 (40 _mm_) to 1.3 (90 _mm_), and g(X) = 1 + 0.25 sin(2&pi;X/0.04) is a pattern of the surface of the aluminium (`attached_to`).

- Strip: 120 x 10 _mm_. Steel (E = 2.1E+11 _Pa_, &nu; = 0.3) and aluminium (E = 7.0E+10 _Pa_, &nu; = 0.33), in plane strain
- Block: 20 x 5 _mm_, polymer (E = 3.0E+09 _Pa_, &nu; = 0.35)
- Indentation: 5 _&mu;m_, which gives a normal force of about 80 _kN/m_
- Slip: 94 _mm_, in steps of 0.5 _mm_

To run the case and create the figure (with Matplotlib):

```
python3 MainKratos.py
python3 plot_results.py
```

The mesh is created with `create_mesh.py`.

## Results

<p align="center">
  <img src="data/sliding_over_materials.png" alt="Friction force and friction coefficient of the nodes of the block" style="width: 800px;"/>
</p>

The relation between the friction and the normal force is compared with the mean of the defined friction coefficient in the length of the block. The mean difference is 0.004, and the maximum one 0.013. The reference assumes a uniform pressure below the block, which is not the case in the simulation.

In the limit of two zones, the friction coefficient of a node is the average of both, with the area of the overlap. The values correspond to the position at the beginning of each step. The properties are illustrative, they do not correspond to given materials.
