# 3D Woven Fiber Mesh Indentation (4×4 Plain Weave)

**Author:** Antigravity / Kratos ContactStructuralMechanicsApplication

**Kratos version:** Current head (`feature/beam-contact`)

**Source files:** [MainKratos.py](source/MainKratos.py)

## Case Specification

This example models a **4×4 interwoven 3D plain-weave fiber mesh** (4 warp + 4 weft circular-section Timoshenko beams, 16 `LinearTimoshenkoBeamElement3D2N` elements per fiber = 128 elements total) clamped around its perimeter and indented at the center by a progressive downward load up to $F = 1200\,\text{N}$.

| Parameter | Value |
|---|---|
| Fiber span $L$ | $1.0\,\text{m}$ |
| Cross-section radius $R$ | $0.015\,\text{m}$ |
| Young's modulus $E$ / Poisson's ratio $\nu$ | $2.0\times 10^9\,\text{Pa}$ / $0.3$ |
| Weave spacing / over-under amplitude | $0.22\,\text{m}$ / $1.15\,R$ |
| Contact formulation | Beam-to-beam **ABC** (`alpha_1 = 10°`, `alpha_2 = 20°`) with self-contact |
| Penalties | $\varepsilon_\parallel = 2.0\times 10^6\,\text{N/m}^2$, $\varepsilon_\perp = 5.0\times 10^5\,\text{N/m}$ |
| Nonlinear strategy | `BeamContactNewtonRaphsonStrategy` (increment cap $0.5\,R$) |

### Initial Configuration

<p align="center">
  <img src="data/initial_weave.png" alt="Initial 4x4 woven fiber mesh" style="width: 650px;"/>
</p>

## Results

As the central warp fibers are indented downward, inter-fiber contact at the 16 over-under crossings transfers load smoothly into the transverse weft fibers and perimeter supports.

### Progressive Indentation Animation

<p align="center">
  <img src="data/indentation.gif" alt="Woven mesh indentation animation" style="width: 650px;"/>
</p>

### Final Deformed State ($F = 1200\,\text{N}$)

<p align="center">
  <img src="data/deformed_weave.png" alt="Deformed 4x4 woven fiber mesh" style="width: 650px;"/>
</p>

### Load–Deflection and Contact Potential

<p align="center">
  <img src="data/load_deflection.png" alt="Load-deflection and contact potential curve" style="width: 650px;"/>
</p>

## How to Run

```bash
python3 source/MainKratos.py
```

## References

- Meier, C., Wall, W. A., Popp, A. (2017). *A unified approach for beam-to-beam contact.* CMAME 315:972–1010.
