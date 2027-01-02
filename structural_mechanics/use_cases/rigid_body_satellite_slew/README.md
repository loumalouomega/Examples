# Slew manoeuvre of a satellite with flexible solar panels

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** requires `AssignRigidBodyProcess`, available in the branch [structural/rigid-body-constraint](https://github.com/loumalouomega/Kratos/tree/structural/rigid-body-constraint)

**Applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [Slew manoeuvre of a satellite with flexible solar panels](source)

## Problem definition

A free satellite rotates 90° about the axis _x_ in 8 s. Its hub is rigid, and its two solar panels are flexible. The hub, meshed with solid elements, is reduced to
the 6 degrees of freedom of its reference node, and the edges of the shells are attached to it.

| | |
|---|---|
| Hub | cube of 1 m, 400 kg/m³, 64 elements `SmallDisplacementElement3D8N` |
| Panels | 4 m x 1 m x 5 mm each one, 64 elements `ShellThinElementCorotational3D4N` |
| Material of the panels | _E_ = 7e10 Pa, _ν_ = 0.3, 2700 kg/m³ |
| Torque on the hub | 136.58 sin(2 _π t_ / 8) N m during 8 s, and zero later |
| Time integration | Bossak, _α_ = -0.3, Δ_t_ = 0.04 s |

The torque rotates 90° a satellite with the same mass and rigid panels, whose moment of inertia is 885.7 kg m².

The only boundary condition is the torque, which is applied to the reference node of the hub. The process computes the mass and the inertia of the hub from its mesh.

The numerical damping of the Bossak scheme is necessary. With the Newmark scheme, integrating the rotations of the shells (`"update_angular_derivatives" : true`) is
unstable in this problem. This is not due to the rigid body: it also happens to a panel whose edge has the same motion prescribed.

## Results

<p align="center">
  <img src="data/satellite_slew.gif" alt="Motion of the satellite" style="width: 550px;"/>
</p>

_Motion of the satellite (not scaled). The rigid hub is orange_

<p align="center">
  <img src="data/satellite_slew.png" alt="Rotation of the hub and deflection of the panels" style="width: 700px;"/>
</p>

- The panels bend up to 0.36 m during the manoeuvre, and the hub oscillates around the solution with rigid panels.
- After the manoeuvre there is no angular momentum, so the mean rotation of the hub stays at 90° (90.06°). The residual vibration of the panels moves it ±0.9°.
- The period of this vibration is 1.44 s. The beam theory for two panels attached to a free hub gives 1.46 s with the bending stiffness of a narrow beam, _E I_, and
  1.39 s with the one of a wide plate, _E I_ / (1 - _ν_²).
- With half the time step the rotation of the hub changes less than 0.2°.

The figure is created by [plot_results.py](source/plot_results.py).
