"""Pure BSD-3-Clause SandboxApplication Example:
Nearly Incompressible Cook's Membrane (nu = 0.4999) — Locking Q1 vs FIC Q1-Q1 vs Q1-P0 (DG0).

Demonstrates volumetric locking relief using SandboxApplication's pure-BSD
`stabilization.mixed_up_elasticity_stabilized` without any FEniCSx dependency,
and generates `data/cooks_membrane_locking.png`.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

import KratosMultiphysics as KM
import KratosMultiphysics.LinearSolversApplication as LSA
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy
from KratosMultiphysics.SandboxApplication.stabilization import mixed_up_elasticity_stabilized


def _cook_xy(xi: float, eta: float):
    """Map unit square (xi, eta) in [0, 1]^2 to Cook's membrane (48 x [44 -> 16])."""
    x = 48.0 * xi
    y_bot = 44.0 * xi
    y_top = 44.0 + 16.0 * xi
    y = y_bot + eta * (y_top - y_bot)
    return x, y


def _build_cook_q4_mesh(mp: KM.ModelPart, n: int, props, element_name: str, cond_name: str):
    """Build an n x n Quadrilateral2D4 Cook's membrane mesh + right-edge traction SubModelPart."""
    right_sub = mp.CreateSubModelPart("RightTraction")
    grid = {}
    nid = 1
    for j in range(n + 1):
        eta = j / n
        for i in range(n + 1):
            xi = i / n
            x, y = _cook_xy(xi, eta)
            node = mp.CreateNewNode(nid, x, y, 0.0)
            grid[(i, j)] = nid
            if i == n:
                right_sub.AddNode(node, 0)
            nid += 1

    eid = 1
    for j in range(n):
        for i in range(n):
            mp.CreateNewElement(
                element_name, eid,
                [grid[(i, j)], grid[(i + 1, j)], grid[(i + 1, j + 1)], grid[(i, j + 1)]],
                props,
            )
            eid += 1

    cid = 1
    for j in range(n):
        cond = mp.CreateNewCondition(cond_name, cid, [grid[(n, j)], grid[(n, j + 1)]], props)
        right_sub.AddCondition(cond, 0)
        cid += 1

    return grid, right_sub


def _solve_elimination(mp: KM.ModelPart, max_iter: int = 10):
    lin_solver = LSA.SparseLUSolver()
    bns = KM.ResidualBasedEliminationBuilderAndSolver(lin_solver)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    conv = KM.ResidualCriteria(1e-11, 1e-11)
    conv.SetEchoLevel(0)
    strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, conv, bns, max_iter, False, True, False)
    strat.SetEchoLevel(0)
    strat.Initialize()
    strat.Check()
    strat.Solve()


def run_displacement_q1(n: int, E_val: float, nu_val: float, ty_val: float):
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    mu = dsl.Constant(mesh, name="mu")
    lam = dsl.Constant(mesh, name="lam")
    ty = dsl.Constant(mesh, name="ty")

    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    t_vec = dsl.as_vector([0.0, ty])
    F = dsl.inner(sigma, eps_v) * dsl.dx - dsl.inner(t_vec, v) * dsl.ds(1)

    form = SandboxForm(
        F, unknown=u, variables={u: KM.DISPLACEMENT},
        constants={
            mu: ("Properties", KM.SHEAR_MODULUS),
            lam: ("Properties", KM.YOUNG_MODULUS),
            ty: ("Properties", KM.FORCE_Y),
        },
        name="cook_disp_q1",
    )

    model = KM.Model()
    mp = model.CreateModelPart("CookDisp", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    mu_num = E_val / (2.0 * (1.0 + nu_val))
    lam_num = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
    props[KM.SHEAR_MODULUS] = mu_num
    props[KM.YOUNG_MODULUS] = lam_num
    props[KM.FORCE_Y] = ty_val

    grid, right_sub = _build_cook_q4_mesh(mp, n, props, "SandboxElement2D4N", "SandboxCondition2D2N")
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X)
        node.AddDof(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)

    form.register(mp, properties=props, boundary_sub_model_parts={1: right_sub})
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-11)
    strat.Solve()
    tip_uy = mp.GetNode(grid[(n, n)]).GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)
    return tip_uy, mp, grid


def run_mixed_up(n: int, E_val: float, nu_val: float, ty_val: float, method: str):
    mesh = dsl.Mesh("Quadrilateral2D4")
    V_u = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    if method == "q1p0":
        V_p = dsl.FunctionSpace(mesh, degree=0, family="DG")
        stab_method = "bbar"
    else:
        V_p = dsl.FunctionSpace(mesh, degree=1)
        stab_method = "fic"
    W = dsl.MixedFunctionSpace(mesh, [V_u, V_p])

    U = dsl.Coefficient(W, name="U")
    V_t = dsl.TestFunction(W, name="V_t")
    u, p = dsl.split(U)
    v, q = dsl.split(V_t)
    mu = dsl.Constant(mesh, name="mu")
    lam = dsl.Constant(mesh, name="lam")
    ty = dsl.Constant(mesh, name="ty")
    f_zero = dsl.as_vector([0.0, 0.0])
    t_vec = dsl.as_vector([0.0, ty])

    F = (
        mixed_up_elasticity_stabilized(
            u, p, v, q, mu=mu, lam=lam, f=f_zero, mesh=mesh,
            alpha_stab=0.25, method=stab_method,
        ) * dsl.dx
        - dsl.inner(t_vec, v) * dsl.ds(1)
    )

    form = SandboxForm(
        F, unknown=U, variables={U: (KM.DISPLACEMENT, KM.PRESSURE)},
        constants={
            mu: ("Properties", KM.SHEAR_MODULUS),
            lam: ("Properties", KM.YOUNG_MODULUS),
            ty: ("Properties", KM.FORCE_Y),
        },
        name=f"cook_mixed_{method}",
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"Cook_{method}", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.CreateNewProperties(1)
    props[KM.SHEAR_MODULUS] = E_val / (2.0 * (1.0 + nu_val))
    props[KM.YOUNG_MODULUS] = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
    props[KM.FORCE_Y] = ty_val

    grid, right_sub = _build_cook_q4_mesh(mp, n, props, "SandboxElement2D4N", "SandboxCondition2D2N")
    if method == "q1p0":
        # DG0 pressure DOF lives exclusively on local node 0 of each element; keep unreferenced nodes fixed
        p_nodes = {elem.GetGeometry()[0].Id for elem in mp.Elements}
        for node in mp.Nodes:
            node.AddDof(KM.DISPLACEMENT_X)
            node.AddDof(KM.DISPLACEMENT_Y)
            if node.Id in p_nodes:
                node.AddDof(KM.PRESSURE)
            if abs(node.X0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)
    else:
        for node in mp.Nodes:
            node.AddDof(KM.DISPLACEMENT_X)
            node.AddDof(KM.DISPLACEMENT_Y)
            node.AddDof(KM.PRESSURE)
            if abs(node.X0) < 1e-12:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Y)

    form.register(mp, properties=props, boundary_sub_model_parts={1: right_sub})
    _solve_elimination(mp)
    tip_uy = mp.GetNode(grid[(n, n)]).GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)
    return tip_uy, mp, grid


def main():
    E_val = 250.0
    nu_val = 0.4999
    F_total = 6.25
    ty_val = F_total / 16.0  # right edge height = 16.0

    meshes = [4, 8, 16]
    results = {"Q1 (Locking)": [], "FIC Q1-Q1": [], "Q1-P0 (DG0)": []}

    last_fic = None
    for n in meshes:
        uy_q1, _, _ = run_displacement_q1(n, E_val, nu_val, ty_val)
        uy_fic, mp_fic, grid_fic = run_mixed_up(n, E_val, nu_val, ty_val, "fic")
        uy_p0, _, _ = run_mixed_up(n, E_val, nu_val, ty_val, "q1p0")
        results["Q1 (Locking)"].append(uy_q1)
        results["FIC Q1-Q1"].append(uy_fic)
        results["Q1-P0 (DG0)"].append(uy_p0)
        last_fic = (mp_fic, grid_fic, n)
        print(f"Mesh {n:2d}x{n:2d} | Q1 Locking: {uy_q1:8.4f} | FIC Q1-Q1: {uy_fic:8.4f} | Q1-P0 (DG0): {uy_p0:8.4f}")

    # Plot convergence + deformed Cook's membrane colored by pressure
    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)

    ax1.plot(meshes, results["Q1 (Locking)"], "o--", color="#d62728", lw=2, label="Standard Q1 (Volumetric Locking)")
    ax1.plot(meshes, results["FIC Q1-Q1"], "s-", color="#1f77b4", lw=2.2, label="Pure-BSD FIC Q1–Q1")
    ax1.plot(meshes, results["Q1-P0 (DG0)"], "^-", color="#2ca02c", lw=2.2, label="Pure-BSD Q1–P0 (DG0)")
    ax1.set_xticks(meshes)
    ax1.set_xticklabels([f"{m}×{m}" for m in meshes])
    ax1.set_xlabel("Mesh Resolution")
    ax1.set_ylabel("Top-Right Tip Vertical Displacement $u_y$")
    ax1.set_title(r"Cook's Membrane ($\nu = 0.4999$): Locking Relief")
    ax1.grid(True, alpha=0.3)
    ax1.legend(frameon=True)

    mp_fic, grid_fic, n_f = last_fic
    polys = []
    p_vals = []
    scale = 2.0
    for elem in mp_fic.Elements:
        geom = elem.GetGeometry()
        pts = [
            (
                nd.X0 + scale * nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0),
                nd.Y0 + scale * nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0),
            )
            for nd in geom
        ]
        polys.append(pts)
        p_vals.append(np.mean([nd.GetSolutionStepValue(KM.PRESSURE, 0) for nd in geom]))

    pc = PolyCollection(polys, array=np.array(p_vals), cmap="coolwarm", edgecolors="k", linewidths=0.35)
    ax2.add_collection(pc)
    ax2.autoscale_view()
    ax2.set_aspect("equal")
    ax2.set_xlabel("x (deformed, 2× scale)")
    ax2.set_ylabel("y")
    ax2.set_title("FIC Q1–Q1 (16×16): Hydrostatic Pressure $p$")
    plt.colorbar(pc, ax=ax2, label="Pressure $p$")

    fig.tight_layout()
    out_png = data_dir / "cooks_membrane_locking.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
