# 3D Timoshenko Beam Pressed into an Elastic Solid Foundation

**Author:** Antigravity / Kratos ContactStructuralMechanicsApplication

**Kratos version:** Current head (`feature/beam-contact`)

**Source files:** [MainKratos.py](source/MainKratos.py)

## Case Specification

A stiff 3D Timoshenko beam (`LinearTimoshenkoBeamElement3D2N`, $E = 2.1\times 10^{11}\,\text{Pa}$, $R = 0.02\,\text{m}$) is pressed into a soft 3D elastic hexahedral foundation (`SmallDisplacementElement3D8N`, $E_s = 1.0\times 10^7\,\text{Pa}$, $\nu_s = 0.3$) under a uniform downward total load $F = 20\,\text{kN}$.

Beam-to-solid-surface contact is enforced via the **Gauss-Point-to-Surface (GPTS) closest-point penalty formulation** (`BeamToSurfaceQuad3D4ContactCondition`) with unique closest-facet assignment per Gauss point to eliminate multi-facet double-counting. An $h$-refinement sequence ($n = 2, 4, 6$ subdivisions per edge, up to 216 Hex8 elements) verifies exact global equilibrium ($< 10^{-15}$) and monotone convergence of the indentation profile.

| Parameter | Value |
|---|---|
| Solid block dimensions | $[0, 1] \times [-0.5, 0.5] \times [-0.5, 0]\,\text{m}^3$ |
| Solid material ($E_s, \nu_s$) | $1.0\times 10^7\,\text{Pa}$, $0.3$ (`LinearElastic3DLaw`) |
| Beam span / radius / $E_b$ | $0.8\,\text{m}$ / $0.02\,\text{m}$ / $2.1\times 10^{11}\,\text{Pa}$ |
| Total downward load $F$ | $20\,\text{kN}$ |
| Contact formulation | Beam-to-surface **GPTS closest point** (`penalty = 1.0e8 N/m²`, 5 Gauss points/segment) |

## Results

### Progressive Indentation Animation ($6 \times 6 \times 6$ Hex8 Mesh)

<p align="center">
  <img src="data/solid_indentation.gif" alt="Beam indenting 3D elastic block animation" style="width: 660px;"/>
</p>

### 3D Coupled Deformed Configuration ($25\times$ Deformation Scale)

<p align="center">
  <img src="data/beam_solid_3d.png" alt="3D beam pressed into elastic solid block" style="width: 660px;"/>
</p>

### Beam Deflection Profile and $h$-Refinement Convergence

<p align="center">
  <img src="data/deflection_and_convergence.png" alt="Beam deflection profile and h-refinement convergence" style="width: 760px;"/>
</p>

## How to Run

```bash
python3 source/MainKratos.py
```

## References

- Steinbrecher, I., Hagmeyer, N., Meier, C., Popp, A. (2025). *A consistent mixed-dimensional coupling approach for 1D Cosserat beams and 2D solid surfaces.* Comput. Mech. 76:1233–1260.
