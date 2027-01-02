"""Pure BSD-3-Clause SandboxApplication Example 1:
2D Elasticity with dsl.constitutive_law, Gauss-point VTK Post-Processing,
Standalone C++ Export (kernel & sympy_gauss modes), and Kokkos GPU Codegen.

Requires ZERO FEniCSx packages (pure BSD-3-Clause).
"""

from pathlib import Path
import tempfile
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.SandboxApplication as Sandbox
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


def main():
    # 1. Define pure-BSD variational elasticity using Kratos's C++ ConstitutiveLaw
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")

    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = dsl.constitutive_law(eps_u, stress_measure="Cauchy")
    F = dsl.inner(sigma, eps_v) * dsl.dx

    # Also build an algebraic Lamé elasticity form for sympy_gauss & GPU export
    E_c = dsl.Constant(mesh, name="E")
    nu_c = dsl.Constant(mesh, name="nu")
    lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
    mu = E_c / (2.0 * (1.0 + nu_c))
    sigma_alg = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    F_alg = dsl.inner(sigma_alg, eps_v) * dsl.dx

    form_cl = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        postprocess={
            KM.CAUCHY_STRESS_VECTOR: dsl.voigt_stress(sigma),
            SMA.VON_MISES_STRESS: dsl.von_mises(sigma),
        },
        name="pure_bsd_cl_elasticity",
    )

    form_alg = SandboxForm(
        F_alg,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E_c: ("Properties", KM.YOUNG_MODULUS), nu_c: ("Properties", KM.POISSON_RATIO)},
        name="pure_bsd_alg_elasticity",
    )

    # 2. Build a 10x10 Q4 plate under uniaxial tension + shear
    model = KM.Model()
    mp = model.CreateModelPart("Plate2D", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 2.0e5
    props[KM.POISSON_RATIO] = 0.3
    props[KM.THICKNESS] = 1.0
    props[KM.CONSTITUTIVE_LAW] = SMA.LinearElasticPlaneStrain2DLaw()

    create_unit_square_mesh(mp, 10, 10, "Quadrilateral2D4", "SandboxElement2D4N", props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X)
        node.AddDof(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        elif abs(node.X0 - 1.0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.01)

    form_cl.register(mp)
    strategy = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strategy.Solve()

    # 3. Query Gauss-point stress & von Mises post-processing via Kratos API
    vm_vals = []
    for elem in mp.Elements:
        vm = elem.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, mp.ProcessInfo)
        vm_vals.extend(float(x) for x in vm)
    max_ux = max(node.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for node in mp.Nodes)
    print(f"[CL Elasticity] Elements={mp.NumberOfElements()}, max(u_x)={max_ux:.6f}, "
          f"mean(von_Mises)={np.mean(vm_vals):.2f}, max(von_Mises)={np.max(vm_vals):.2f}")

    # 4. Bake standalone Kratos C++ (kernel + sympy_gauss) AND Kokkos GPU batched kernel
    with tempfile.TemporaryDirectory() as export_root:
        root = Path(export_root)
        f_kern = form_cl.export_cpp(root / "cpp_kernel", class_name="BakedCLElasticity2D4N", mode="kernel")
        f_sym = form_alg.export_cpp(root / "cpp_sympy_gauss", class_name="BakedGaussElasticity2D4N", mode="sympy_gauss")
        f_gpu = form_alg.export_gpu_cpp(root / "gpu_kokkos", class_name="BakedElasticityQ4", backend="kokkos")
        print(f"[Export] kernel mode     -> {sorted(p.name for p in f_kern.values())}")
        print(f"[Export] sympy_gauss mode-> {sorted(p.name for p in f_sym.values())}")
        print(f"[Export] Kokkos GPU mode -> {sorted(p.name for p in f_gpu.values())}")


if __name__ == "__main__":
    main()
