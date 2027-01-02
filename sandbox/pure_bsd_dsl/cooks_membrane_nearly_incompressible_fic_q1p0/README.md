# Nearly Incompressible Cook's Membrane ($\nu = 0.4999$): Volumetric Locking vs Pure-BSD FIC Q1–Q1 & Q1–P0 (`DG0`)

**Application:** `SandboxApplication` (+ `LinearSolversApplication`)

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Classic plane-strain Cook's membrane ($48 \times [44 \to 16]$, clamped left edge $x = 0$, shear load $F_y = 6.25$ on the right edge via `SandboxCondition2D2N` `ds(1)`) in the nearly incompressible limit ($E = 250$, $\nu = 0.4999$, $\lambda/\mu \approx 5{,}000$), comparing three `Quadrilateral2D4` formulations written in pure-BSD `dsl`:
1. **Standard Q1 displacement**: exhibits severe volumetric locking.
2. **Pure-BSD FIC-stabilized Q1–Q1** (`stabilization.mixed_up_elasticity_stabilized(method="fic")`): equal-order $(\mathbf{u}, p)$ with pressure-gradient stabilization.
3. **Pure-BSD Q1–P0 (`DG0`)** (`stabilization.mixed_up_elasticity_stabilized(method="bbar")`): piecewise-constant `DG0` pressure per element.

## Verified Results

Top-right tip vertical displacement $u_y$ across mesh refinement:

| Mesh | Standard Q1 (Locking) | Pure-BSD FIC Q1–Q1 | Pure-BSD Q1–P0 (`DG0`) |
| :---: | ---: | ---: | ---: |
| `4×4` | `0.1302` | `0.5053` | `0.3923` |
| `8×8` | `0.1338` | `0.5079` | `0.4505` |
| `16×16` | `0.1445` | `0.4933` | `0.4719` |

<p align="center">
  <img src="data/cooks_membrane_locking.png" alt="Cook's membrane volumetric locking relief" style="width: 720px;"/>
</p>
