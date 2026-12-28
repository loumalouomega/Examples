# 7-Fiber Braided Wire Rope Under Axial Tension and Twisting

**Author:** Antigravity / Kratos ContactStructuralMechanicsApplication

**Kratos version:** Current head (`feature/beam-contact`)

**Source files:** [MainKratos.py](source/MainKratos.py)

## Case Specification

Inspired by the multi-fiber wire rope twisting benchmark of Meier et al. (2017), this example models a **7-fiber bundle** (1 central core fiber + 6 surrounding ring fibers at radial spacing $2.15\,R$) using geometrically nonlinear 3D Timoshenko beams (`NonLinearTimoshenkoBeamElement3D2N`).

The bundle is clamped at $x = 0$, pre-tensioned axially with a total load of $F_x = 1000\,\text{N}$, and twisted incrementally at $x = L$ while `BeamContactSearchProcess` tracks all inter-fiber self-contact pairs with the All-Angle Beam Contact (ABC) formulation and `BeamContactNewtonRaphsonStrategy` caps per-iteration nodal increments to $0.005\,\text{m}$.

| Parameter | Value |
|---|---|
| Rope length $L$ | $5.0\,\text{m}$ (10 nonlinear elements per fiber) |
| Fiber radius $R$ | $0.01\,\text{m}$ |
| Young's modulus $E$ / Poisson's ratio $\nu$ | $1.0\times 10^9\,\text{Pa}$ / $0.3$ |
| Axial tension $F_x$ | $1000\,\text{N}$ total |
| Contact formulation | Beam-to-beam **ABC** + self-contact (`self_contact_exclusion_length_factor = 4.0`) |
| Penalties | $\varepsilon_\parallel = 1.0\times 10^5\,\text{N/m}^2$, $\varepsilon_\perp = 1.0\times 10^4\,\text{N/m}$ |
| Increment cap | $0.005\,\text{m}$ per Newton iteration |

### Initial Configuration (Pre-Tensioned)

<p align="center">
  <img src="data/rope_initial.png" alt="Initial 7-fiber rope" style="width: 720px;"/>
</p>

## Results

As the end twist increases, the 6 outer fibers wind helically around the core and come into active line-to-line / ABC contact, generating a smooth, monotonically increasing twisting torque response.

### Twisting Animation

<p align="center">
  <img src="data/rope_twist.gif" alt="7-fiber rope twisting animation" style="width: 720px;"/>
</p>

### Final Twisted Configuration

<p align="center">
  <img src="data/rope_twisted.png" alt="Twisted 7-fiber rope" style="width: 720px;"/>
</p>

### Torque Curve and Inter-Fiber Contact Potential

<p align="center">
  <img src="data/torque_curve.png" alt="7-fiber rope torque and contact potential curve" style="width: 650px;"/>
</p>

## How to Run

```bash
python3 source/MainKratos.py
```

## References

- Meier, C., Wall, W. A., Popp, A. (2017). *A unified approach for beam-to-beam contact.* CMAME 315:972–1010.
- Meier, C., Grill, M. J., Wall, W. A., Popp, A. (2016). *Geometrically exact beam elements and smooth contact schemes for the modeling of fiber-based materials and structures.* arXiv:1611.06436.
