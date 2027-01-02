# Pure-BSD 2D Elasticity with `dsl.constitutive_law`, Post-Processing, and C++ / GPU Export

**Application:** `SandboxApplication` (+ `StructuralMechanicsApplication`)

**Kratos version:** 10.4

**License / Dependencies:** **100% Pure BSD-3-Clause** (zero FEniCSx packages required)

**Source files:** [`source/MainKratos.py`](source/MainKratos.py)

## Case Specification

Demonstrates the complete pure-BSD solid-mechanics workflow on a `10×10` `Quadrilateral2D4` plate:
1. Calls Kratos's C++ `LinearElasticPlaneStrain2DLaw` directly from the variational form via `dsl.constitutive_law(eps_u)` with automatic tangent assembly.
2. Evaluates Gauss-point `CAUCHY_STRESS_VECTOR` and `VON_MISES_STRESS` via Kratos's native `Element::CalculateOnIntegrationPoints`.
3. Graduates ("bakes") the prototype form into standalone, zero-`SandboxApplication` Kratos C++20 Elements in both `"kernel"` and Kratos-classic `"sympy_gauss"` modes, plus a device-callable **Kokkos GPU** batched assembly kernel (`export_gpu_cpp(backend="kokkos")`).

## Verified Results

- `Elements = 100`, `max(u_x) = 0.010000`, `mean(von_Mises) = 2213.70`, `max(von_Mises) = 3007.61`
- Exports standalone C++20 `.h`/`.cpp`/`CMakeLists.txt`/`registration_snippet.inc`/`test_*.cpp` and `baked_elasticity_q4_gpu_kokkos.hpp`.
