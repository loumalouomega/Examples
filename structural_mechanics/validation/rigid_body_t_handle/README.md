# Free rotation of a T-handle

**Author:** Vicente Mataix Ferrandiz

**Kratos version:** requires `AssignRigidBodyProcess`, available in the branch [structural/rigid-body-constraint](https://github.com/loumalouomega/Kratos/tree/structural/rigid-body-constraint)

**Applications:** `StructuralMechanicsApplication` and `LinearSolversApplication`

**Source files:** [Free rotation of a T-handle](source)

## Problem definition

A rigid T-handle spins without forces about the axis of its stem, which is the one of the intermediate moment of inertia. This rotation is unstable: with a small
perturbation the handle flips 180° periodically, which is known as the Dzhanibekov effect or the tennis racket theorem. This checks the mass properties obtained
from the mesh, the gyroscopic forces and the time integration of finite rotations.

| | |
|---|---|
| Crossbar | 10 cm x 2 cm x 2 cm |
| Stem | 2 cm x 4 cm x 2 cm |
| Mesh | 56 elements `SmallDisplacementElement3D8N`, all of them rigid |
| Density | 7850 kg/m³ |
| Initial angular velocity | (0.1, 10, 0) rad/s |
| Time integration | Newmark, Δ_t_ = 0.001 s |

The process creates the reference node at the centre of mass with `"reference_point" : "center_of_mass"`, and computes the mass and the inertia tensor from the
mesh and the density. The moments of inertia about the axes _x_, _y_ and _z_ have the ratios 0.328 : 0.750 : 1.

The `"newmark"` scheme needs `"update_angular_derivatives" : true` to integrate the rotations. The initial angular acceleration is given too, because it is not zero:
it is the solution of the Euler equations for the initial angular velocity.

## Results

<p align="center">
  <img src="data/t_handle.gif" alt="Motion of the handle" style="width: 450px;"/>
</p>

_Motion of the handle, 2 times slower_

The reference solution is a Runge-Kutta integration of the Euler equations, included in [plot_results.py](source/plot_results.py). It uses the analytical inertia of
the two boxes, not the mesh.

<p align="center">
  <img src="data/stem_direction.png" alt="Angle between the stem and its initial direction" style="width: 700px;"/>
</p>

The largest difference of the position of the end of the stem during the 5 s, with two flips, is 1.9 % of its distance to the centre of mass. The motion is unstable,
so the differences grow in each flip. The time step has to be small: during the first 2 s the largest component of the difference is

| Δ_t_ [s] | Difference / distance |
|---|---|
| 0.002 | 4.4e-4 |
| 0.001 | 1.1e-4 |
| 0.0005 | 2.8e-5 |

which is the second order convergence of the scheme.
