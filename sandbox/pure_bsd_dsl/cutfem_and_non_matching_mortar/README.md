# Pure-BSD Level-Set Cut-FEM (Nitsche) & Non-Matching Mortar Interface Coupling

**Application:** `SandboxApplication`

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Demonstrates runtime custom quadrature (`allow_custom_quadrature=True`) in `SandboxApplication`:
1. **Cut-FEM Poisson with Immersed Nitsche Boundary**: clips a `6×6` `Triangle2D3` background mesh against a tilted level-set $\phi(x, y) = x + 0.35 y - 0.65 = 0$ via `apply_level_set_cut_quadrature` and weakly enforces Dirichlet conditions on the immersed interface (`ds(1)`).
2. **Non-Matching Mortar / Nitsche Interface**: couples a `3×3` `Quadrilateral2D4` left subdomain (`x ∈ [0, 0.5]`) to a non-matching `5×5` `Quadrilateral2D4` right subdomain (`x ∈ [0.5, 1]`) via `link_non_matching_interface` (`dS(1)`).

## Verified Results

- **Cut-FEM Nitsche**: `26` inside, `16` cut, `30` outside elements; linear patch error `1.78e-15`.
- **Non-Matching Mortar Q4**: `7` clip-intersected Mortar pairs; linear patch error `2.00e-15`.
