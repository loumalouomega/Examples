# Dynamic 3D Beam-on-Beam Impact and Elastic Rebound

**Author:** Antigravity / Kratos ContactStructuralMechanicsApplication

**Kratos version:** Current head (`feature/beam-contact`)

**Source files:** [MainKratos.py](source/MainKratos.py)

## Case Specification

A free 3D Timoshenko beam (`NonLinearTimoshenkoBeamElement3D2N`) travelling downward at initial velocity $v_z = -0.5\,\text{m/s}$ impacts a clamped crossing beam below it, deforms elastically during contact, and rebounds.

Time integration uses Kratos's undamped Newmark-Bossak scheme (`StructuralMechanicsBossakScheme` with `damp_factor_m = 0.0`, i.e., $\gamma = 0.5, \beta = 0.25$). Two crossing angles are simulated:
1. **$45^\circ$ crossing (`point_only`)**: verifies kinetic $\leftrightarrow$ strain $\leftrightarrow$ contact potential energy exchange and total energy conservation ($< 0.01\%$ drift).
2. **$15^\circ$ shallow crossing (`abc_potential`)**: verifies the **energy-conserving potential-based ABC blend** strictly inside the transition interval $[\alpha_1, \alpha_2] = [10^\circ, 20^\circ]$ ($< 0.02\%$ drift).

| Parameter | Value |
|---|---|
| Beam span $L$ / radius $R$ | $0.4\,\text{m}$ / $0.01\,\text{m}$ |
| Young's modulus $E$ / density $\rho$ | $1.0\times 10^9\,\text{Pa}$ / $1000\,\text{kg/m}^3$ |
| Initial impact velocity $v_z$ | $-0.5\,\text{m/s}$ |
| Time step $\Delta t$ | $5.0\times 10^{-5}\,\text{s}$ (undamped Newmark $\gamma = 0.5, \beta = 0.25$) |
| Penalties | $\varepsilon_\parallel = 5.0\times 10^5\,\text{N/m}^2$, $\varepsilon_\perp = 5.0\times 10^4\,\text{N/m}$ |

## Results

### Dynamic Impact & Rebound Animation ($45^\circ$)

<p align="center">
  <img src="data/impact_rebound.gif" alt="Dynamic 3D beam impact and rebound animation" style="width: 650px;"/>
</p>

### Key Snapshots (Approach, Peak Impact, Elastic Rebound)

<p align="center">
  <img src="data/impact_sequence.png" alt="Beam impact sequence snapshots" style="width: 780px;"/>
</p>

### Energy Partition and Conservation History

<p align="center">
  <img src="data/energy_history.png" alt="Energy conservation history for point_only and abc_potential" style="width: 780px;"/>
</p>

## How to Run

```bash
python3 source/MainKratos.py
```

## References

- Wriggers, P., Zavarise, G. (1997). *On contact between three-dimensional beams undergoing large deflections.* Commun. Numer. Meth. Eng. 13:429–438.
- Meier, C., Wall, W. A., Popp, A. (2017). *A unified approach for beam-to-beam contact.* CMAME 315:972–1010.
