# Roll-up of a strip with a rigid end

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** requires `AssignRigidBodyProcess`, available in the branch [structural/rigid-body-constraint](https://github.com/loumalouomega/Kratos/tree/structural/rigid-body-constraint)

**Applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [Roll-up of a strip with a rigid end](source)

## Problem definition

A clamped strip, meshed with shell elements, has a block meshed with solid elements at its free end. The block is rigid, and the edge of the strip is part of it.
A moment applied to the reference node of the block bends the strip until its end has rotated 270°. This checks the formulation of finite rotations of the rigid
bodies, and that the rigid region transfers the moment from the solid to the rotations of the shell.

| | |
|---|---|
| Strip | length _L_ = 10 m, width 1 m, thickness 0.1 m, 40 x 2 elements `ShellThinElementCorotational3D4N` |
| Rigid block | 1 m x 1 m x 0.4 m, 16 elements `SmallDisplacementElement3D8N` |
| Material | _E_ = 1.2e7 Pa, _ν_ = 0, so _E I_ = 1000 N m² |
| Load | moment _M_ = 1.5 _π E I_ / _L_ = 471.2 N m, in 50 steps |

The whole region is made rigid with the process:

```json
{
    "python_module" : "assign_rigid_body_process",
    "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication",
    "process_name"  : "AssignRigidBodyProcess",
    "Parameters"    : {
        "model_part_name"                : "Structure.RigidBody",
        "reference_node_model_part_name" : "Structure.ReferenceNode"
    }
}
```

The moment is constant along the strip, so it becomes an arc of circumference of angle _θ_ = _M L_ / (_E I_). Its end is at _x_ = _L_ sin _θ_ / _θ_ and
_z_ = _L_ (1 - cos _θ_) / _θ_.

## Results

<p align="center">
  <img src="data/strip_roll_up.gif" alt="Deformed shape. The rigid block is orange" style="width: 600px;"/>
</p>

_Deformed shape (not scaled). The rigid block is orange_

<p align="center">
  <img src="data/strip_end_path.png" alt="Path of the end of the strip" style="width: 600px;"/>
</p>

| | Largest difference with the exact solution |
|---|---|
| Rotation of the end of the strip | 1.5e-11 rad |
| Position of the end of the strip | 1.9e-4 _L_ |

The difference of the position is the one of the discretization of the arc with straight elements. The figure is created by
[plot_results.py](source/plot_results.py).
