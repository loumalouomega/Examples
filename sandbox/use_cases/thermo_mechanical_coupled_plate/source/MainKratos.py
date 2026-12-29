"""Quadratic (Quadrilateral2D9) Coupled Thermo-Mechanical Plate with Nonlinear Diffusion & Robin Cooling.

Demonstrates:
- High-order quadratic Q2 elements (Quadrilateral2D9 + Line2D3 conditions)
- Multi-physics sequential coupling on a shared Kratos ModelPart:
  1. Nonlinear heat transfer: k(T) = k0 * (1 + beta * (T - T0)) with localized Neumann
     heating on the bottom edge ds(1) and Robin convective cooling on top/right edges ds(2)
  2. 2D plane-strain linear elasticity with thermal expansion reading the solved TEMPERATURE
     field directly as a UFL Coefficient
"""

from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox  # noqa: F401
import basix.ufl
import ufl

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


def create_q2_boundary_conditions(mp, sub_name, cond_name, props, predicate):
    """Create Line2D3 (3-node quadratic) exterior edge conditions on Quadrilateral2D9 mesh."""
    sub = mp.CreateSubModelPart(sub_name)
    cid = len(mp.Conditions) + 1
    # Quadrilateral2D9 Kratos edge node triplets (corner0, corner1, midside):
    # bottom: (0,1,4), right: (1,2,5), top: (2,3,6), left: (3,0,7)
    edge_triplets = [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)]
    seen = set()
    for elem in mp.Elements:
        g = elem.GetGeometry()
        for a, b, m in edge_triplets:
            nodes = [g[a], g[b], g[m]]
            if all(predicate(n) for n in nodes):
                key = frozenset(n.Id for n in nodes)
                if key in seen:
                    continue
                seen.add(key)
                cond = mp.CreateNewCondition(cond_name, cid, [n.Id for n in nodes], props)
                sub.AddCondition(cond)
                for n in nodes:
                    sub.AddNode(n, 0)
                cid += 1
    return sub


def main():
    nx, ny = 10, 10  # 10x10 Q2 quads -> 441 nodes
    T_ref = 300.0
    k0_val = 20.0
    h_conv_val = 15.0
    q_heat_val = 1200.0
    E_val = 200.0e3
    nu_val = 0.3
    alpha_th = 1.2e-5

    # --- Stage 1: Nonlinear Thermal Problem on Quadrilateral2D9 ---
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 2, shape=(2,)))
    Vt = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "quadrilateral", 2))
    T = ufl.Coefficient(Vt)
    w = ufl.TestFunction(Vt)
    x = ufl.SpatialCoordinate(mesh)
    k0_c = ufl.Constant(mesh)
    h_c = ufl.Constant(mesh)
    q_c = ufl.Constant(mesh)

    # Temperature-dependent thermal conductivity + Gaussian heat flux on bottom edge
    k_nl = k0_c * (1.0 + 0.002 * (T - T_ref))
    q_profile = q_c * ufl.exp(-12.0 * (x[0] - 0.5) ** 2)
    F_thermal = (
        k_nl * ufl.inner(ufl.grad(T), ufl.grad(w)) * ufl.dx
        - q_profile * w * ufl.ds(1)
        + h_c * (T - T_ref) * w * ufl.ds(2)
    )

    model = KM.Model()
    mp_th = model.CreateModelPart("ThermalPlate")
    mp_th.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props_th = mp_th.GetProperties()[1]
    props_th.SetValue(KM.CONDUCTIVITY, k0_val)
    props_th.SetValue(KM.CONVECTION_COEFFICIENT, h_conv_val)
    props_th.SetValue(KM.HEAT_FLUX, q_heat_val)

    form_th = SandboxForm(
        F_thermal,
        unknown=T,
        variables={T: KM.TEMPERATURE},
        constants={
            k0_c: ("Properties", KM.CONDUCTIVITY),
            h_c: ("Properties", KM.CONVECTION_COEFFICIENT),
            q_c: ("Properties", KM.HEAT_FLUX),
        },
        metadata={"quadrature_degree": 5},
        name="nonlinear_thermal_q2",
    )
    form_th.compile()
    create_unit_square_mesh(mp_th, nx, ny, "Quadrilateral2D9", form_th.element_name, props_th)

    sub_heat = create_q2_boundary_conditions(
        mp_th, "BottomHeat", form_th.condition_name, props_th, lambda n: abs(n.Y0) < 1e-12
    )
    sub_cool = create_q2_boundary_conditions(
        mp_th,
        "RobinCool",
        form_th.condition_name,
        props_th,
        lambda n: abs(n.Y0 - 1.0) < 1e-12 or abs(n.X0 - 1.0) < 1e-12,
    )
    form_th.register(mp_th, properties=props_th, boundary_sub_model_parts={1: sub_heat, 2: sub_cool})

    KM.VariableUtils().AddDof(KM.TEMPERATURE, mp_th)
    for n in mp_th.Nodes:
        n.SetSolutionStepValue(KM.TEMPERATURE, T_ref)
        if abs(n.X0) < 1e-12:
            n.Fix(KM.TEMPERATURE)
            n.SetSolutionStepValue(KM.TEMPERATURE, T_ref)

    create_newton_raphson_strategy(mp_th, max_iterations=15, abs_tol=1e-10).Solve()
    temps = [n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp_th.Nodes]
    print(f"Thermal Q2 solved: T_min = {min(temps):.2f} K, T_max = {max(temps):.2f} K")

    # --- Stage 2: Mechanical Thermal-Expansion Problem on Quadrilateral2D9 ---
    Vu = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "quadrilateral", 2, shape=(2,)))
    u = ufl.Coefficient(Vu)
    v = ufl.TestFunction(Vu)
    T_field = ufl.Coefficient(Vt)
    E_c = ufl.Constant(mesh)
    nu_c = ufl.Constant(mesh)

    lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
    mu = E_c / (2.0 * (1.0 + nu_c))
    eps_tot = ufl.sym(ufl.grad(u))
    eps_th = alpha_th * (T_field - T_ref) * ufl.Identity(2)
    eps_el = eps_tot - eps_th
    sigma = lam * ufl.tr(eps_el) * ufl.Identity(2) + 2.0 * mu * eps_el
    F_mech = ufl.inner(sigma, ufl.sym(ufl.grad(v))) * ufl.dx

    mp_m = model.CreateModelPart("MechPlate")
    mp_m.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp_m.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props_m = mp_m.GetProperties()[1]
    props_m.SetValue(KM.YOUNG_MODULUS, E_val)
    props_m.SetValue(KM.POISSON_RATIO, nu_val)

    form_m = SandboxForm(
        F_mech,
        unknown=u,
        variables={u: KM.DISPLACEMENT, T_field: KM.TEMPERATURE},
        constants={E_c: ("Properties", KM.YOUNG_MODULUS), nu_c: ("Properties", KM.POISSON_RATIO)},
        metadata={"quadrature_degree": 4},
        name="thermo_elastic_q2",
    )
    form_m.register(mp_m, properties=props_m, element_name="SandboxThermoElast2D9N")
    create_unit_square_mesh(mp_m, nx, ny, "Quadrilateral2D9", "SandboxThermoElast2D9N", props_m)

    # Transfer nodal temperature field from Stage 1
    for n_m, n_t in zip(mp_m.Nodes, mp_th.Nodes):
        n_m.SetSolutionStepValue(KM.TEMPERATURE, n_t.GetSolutionStepValue(KM.TEMPERATURE))

    KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, mp_m)
    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, mp_m)
    for n in mp_m.Nodes:
        if abs(n.X0) < 1e-12:
            n.Fix(KM.DISPLACEMENT_X)
            n.Fix(KM.DISPLACEMENT_Y)

    create_newton_raphson_strategy(mp_m, max_iterations=5, abs_tol=1e-11).Solve()
    umag = [
        np.hypot(n.GetSolutionStepValue(KM.DISPLACEMENT_X), n.GetSolutionStepValue(KM.DISPLACEMENT_Y))
        for n in mp_m.Nodes
    ]
    print(f"Thermo-mechanical Q2 solved: max |u| = {max(umag):.6e}")

    # Save figure
    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xs = np.array([n.X0 for n in mp_m.Nodes])
        ys = np.array([n.Y0 for n in mp_m.Nodes])
        ts = np.array([n.GetSolutionStepValue(KM.TEMPERATURE) for n in mp_m.Nodes])
        ux = np.array([n.GetSolutionStepValue(KM.DISPLACEMENT_X) for n in mp_m.Nodes])
        uy = np.array([n.GetSolutionStepValue(KM.DISPLACEMENT_Y) for n in mp_m.Nodes])

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), dpi=150)
        c1 = ax1.tricontourf(xs, ys, ts, levels=24, cmap="inferno")
        fig.colorbar(c1, ax=ax1, label="Temperature [K]")
        ax1.set_aspect("equal")
        ax1.set_title("Nonlinear Thermal Field (Q2 + Robin Cooling)")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")

        scale = 150.0
        c2 = ax2.tricontourf(xs + scale * ux, ys + scale * uy, np.hypot(ux, uy) * 1e3, levels=24, cmap="plasma")
        fig.colorbar(c2, ax=ax2, label="|u| [×10⁻³]")
        ax2.set_aspect("equal")
        ax2.set_title(f"Thermal Expansion (Q2, {scale:.0f}× Exaggerated)")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")

        fig.tight_layout()
        out_png = data_dir / "thermo_mechanical_q2_results.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
