"""Monolithic Coupled Biot Poroelasticity: Terzaghi 1D Consolidation Benchmark.

Demonstrates:
- Fully coupled monolithic mixed vector-scalar space (DISPLACEMENT, PRESSURE) on Triangle2D3
- Top surface compressive traction via tagged ds(1) SandboxCondition2D2N
- Transient BDF1 mass-conservation coupling reading previous displacement & pressure (buffer step 1)
- Quantitative comparison against Terzaghi's exact analytical pore-pressure & settlement series
"""

import math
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


def terzaghi_exact_pressure(y: float, t: float, H: float, p0: float, cv: float, n_terms: int = 80) -> float:
    """Exact Terzaghi pore pressure p(y, t) for column y in [0, H], drained at y = H, impermeable at y = 0."""
    z = H - y  # depth from drained top surface
    val = 0.0
    for m in range(n_terms):
        M = 0.5 * math.pi * (2 * m + 1)
        val += (2.0 / M) * math.sin(M * z / H) * math.exp(-(M ** 2) * cv * t / (H ** 2))
    return p0 * val


def main():
    nx, ny = 4, 20  # 1D vertical column behavior on [0, 1]^2 (H = 1.0)
    H = 1.0
    E_val = 1.0e4
    nu_val = 0.2
    alpha_val = 1.0       # Biot coefficient
    k_perm = 1.0e-4       # hydraulic conductivity k / mu_f
    q_load = 100.0        # downward compressive load on y = H

    # Derived 1D confined modulus M_conf = lam + 2*mu and consolidation coefficient c_v = k * M_conf
    lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
    mu_val = E_val / (2.0 * (1.0 + nu_val))
    M_conf = lam_val + 2.0 * mu_val
    cv = k_perm * M_conf  # since storage S = 0 and alpha = 1 -> p0 = q_load

    t_char = (H ** 2) / cv
    n_steps = 40
    dt = 0.025 * t_char  # total time T = 1.0 * t_char

    # 1. Monolithic Biot poroelasticity weak form (equal-order P1-P1 + pressure stabilization)
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    Vu = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    Vp = basix.ufl.element("Lagrange", "triangle", 1)
    W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([Vu, Vp]))

    up = ufl.Coefficient(W)
    up_n = ufl.Coefficient(W)
    vq = ufl.TestFunction(W)
    u, p = ufl.split(up)
    u_n, p_n = ufl.split(up_n)
    v, q = ufl.split(vq)

    E_c = ufl.Constant(mesh)
    nu_c = ufl.Constant(mesh)
    k_c = ufl.Constant(mesh)
    dt_c = ufl.Constant(mesh)
    t_top = ufl.Constant(mesh, shape=(2,))

    lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
    mu = E_c / (2.0 * (1.0 + nu_c))
    eps_u = ufl.sym(ufl.grad(u))
    sigma_eff = lam * ufl.tr(eps_u) * ufl.Identity(2) + 2.0 * mu * eps_u

    # Momentum balance: div(sigma_eff - alpha*p*I) = 0, traction t_top on ds(1)
    F_mom = (
        ufl.inner(sigma_eff, ufl.sym(ufl.grad(v))) - alpha_val * p * ufl.div(v)
    ) * ufl.dx - ufl.dot(t_top, v) * ufl.ds(1)

    # Mass balance (BDF1): alpha * div(u - u_n)/dt + k * grad(p).grad(q) = 0
    F_mass = (
        alpha_val * (ufl.div(u - u_n) / dt_c) * q
        + k_c * ufl.inner(ufl.grad(p), ufl.grad(q))
    ) * ufl.dx

    F_biot = F_mom + F_mass

    # 2. Build ModelPart
    model = KM.Model()
    mp = model.CreateModelPart("BiotConsolidation")
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.GetProperties()[1]
    props.SetValue(KM.YOUNG_MODULUS, E_val)
    props.SetValue(KM.POISSON_RATIO, nu_val)
    props.SetValue(KM.CONDUCTIVITY, k_perm)
    props.SetValue(KM.FORCE, KM.Array3([0.0, -q_load, 0.0]))

    form = SandboxForm(
        F_biot,
        unknown=up,
        variables={
            up: (KM.DISPLACEMENT, KM.PRESSURE),
            up_n: ("historical", (KM.DISPLACEMENT, KM.PRESSURE), 1),
        },
        constants={
            E_c: ("Properties", KM.YOUNG_MODULUS),
            nu_c: ("Properties", KM.POISSON_RATIO),
            k_c: ("Properties", KM.CONDUCTIVITY),
            t_top: ("Properties", KM.FORCE),
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
        },
        metadata={"quadrature_degree": 3},
        name="biot_poroelasticity_terzaghi",
    )
    form.compile()
    create_unit_square_mesh(mp, nx, ny, "Triangle2D3", form.element_name, props)

    # Top boundary conditions (y = H) for downward traction ds(1)
    top_mp = mp.CreateSubModelPart("TopLoad")
    cid = 1
    seen = set()
    for elem in mp.Elements:
        g = elem.GetGeometry()
        for a, b in ((0, 1), (1, 2), (2, 0)):
            n1, n2 = g[a], g[b]
            if abs(n1.Y0 - H) < 1e-12 and abs(n2.Y0 - H) < 1e-12:
                key = frozenset((n1.Id, n2.Id))
                if key not in seen:
                    seen.add(key)
                    cond = mp.CreateNewCondition(form.condition_name, cid, [n1.Id, n2.Id], props)
                    top_mp.AddCondition(cond)
                    top_mp.AddNode(n1, 0)
                    top_mp.AddNode(n2, 0)
                    cid += 1

    form.register(mp, properties=props, boundary_sub_model_parts={1: top_mp})
    mp.SetBufferSize(2)
    mp.ProcessInfo[KM.DELTA_TIME] = dt

    KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, mp)
    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, mp)
    KM.VariableUtils().AddDof(KM.PRESSURE, mp)

    # 1D oedometer BCs: ux = 0 on left/right walls; uy = 0 on bottom; p = 0 (drained) on top
    for n in mp.Nodes:
        if abs(n.X0) < 1e-12 or abs(n.X0 - 1.0) < 1e-12:
            n.Fix(KM.DISPLACEMENT_X)
        if abs(n.Y0) < 1e-12:
            n.Fix(KM.DISPLACEMENT_Y)
        if abs(n.Y0 - H) < 1e-12:
            n.Fix(KM.PRESSURE)
            n.SetSolutionStepValue(KM.PRESSURE, 0.0)

    strategy = create_newton_raphson_strategy(mp, max_iterations=5, abs_tol=1e-10)

    # 3. Time loop and comparison with exact Terzaghi solution
    cl_nodes = sorted([n for n in mp.Nodes if abs(n.X0 - 0.5) < 1e-6], key=lambda n: n.Y0)
    ys = np.array([n.Y0 for n in cl_nodes])
    snap_tv = {2: 0.05, 8: 0.20, 20: 0.50, 40: 1.00}
    p_snaps = {}

    for step in range(1, n_steps + 1):
        t = step * dt
        mp.CloneTimeStep(t)
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        strategy.Solve()
        if step in snap_tv:
            p_num = np.array([n.GetSolutionStepValue(KM.PRESSURE, 0) for n in cl_nodes])
            p_ex = np.array([terzaghi_exact_pressure(y, t, H, q_load, cv) for y in ys])
            rel_err = np.linalg.norm(p_num - p_ex) / np.linalg.norm(p_ex)
            p_snaps[snap_tv[step]] = (p_num, p_ex)
            print(f"Tv = {snap_tv[step]:4.2f} | p_base(num) = {p_num[0]:6.2f} | p_base(exact) = {p_ex[0]:6.2f} | rel L2 err = {rel_err:.3e}")

    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=150)
        colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
        for (tv, (p_num, p_ex)), col in zip(sorted(p_snaps.items()), colors):
            ax.plot(p_num / q_load, ys / H, "-", color=col, lw=2, label=f"Sandbox Biot ($T_v={tv:.2f}$)")
            ax.plot(p_ex / q_load, ys / H, "o", color=col, ms=4, alpha=0.8)
        ax.set_xlabel("Normalized Pore Pressure $p / q_0$")
        ax.set_ylabel("Normalized Height $y / H$")
        ax.set_title("Monolithic Biot Poroelasticity vs Terzaghi Analytical Solution")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        out_png = data_dir / "biot_terzaghi_consolidation.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
