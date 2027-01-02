"""Pure-BSD Demo: Higher-Order P3/P4 Lagrange, 3D Serendipity H20 & Exact IGA NURBS.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + iga_nurbs.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import math
import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.iga_nurbs import make_exact_quarter_annulus_nurbs
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy
from KratosMultiphysics.SandboxApplication.reference_elements import KRATOS_LOCAL_COORDS

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def build_unit_square_tri_mesh(mp: KM.ModelPart, nx: int, ny: int, geom_name: str, elem_name: str, props):
    """Build a structured 2-triangle-per-cell mesh for Triangle2D3/6/10/15."""
    ref = KRATOS_LOCAL_COORDS[geom_name]
    node_map = {}
    nid = 1
    eid = 1

    def _get_or_create_node(x: float, y: float) -> int:
        nonlocal nid
        key = (round(x, 10), round(y, 10))
        if key not in node_map:
            nd = mp.CreateNewNode(nid, x, y, 0.0)
            nd.AddDof(KM.TEMPERATURE)
            node_map[key] = nid
            nid += 1
        return node_map[key]

    for j in range(ny):
        y0, y1 = j / ny, (j + 1) / ny
        for i in range(nx):
            x0, x1 = i / nx, (i + 1) / nx
            tris = [
                ((x0, y0), (x1, y0), (x0, y1)),
                ((x1, y1), (x0, y1), (x1, y0)),
            ]
            for v0, v1, v2 in tris:
                conn = []
                for xi, eta in ref:
                    px = (1.0 - xi - eta) * v0[0] + xi * v1[0] + eta * v2[0]
                    py = (1.0 - xi - eta) * v0[1] + xi * v1[1] + eta * v2[1]
                    conn.append(_get_or_create_node(px, py))
                mp.CreateNewElement(elem_name, eid, conn, props)
                eid += 1


def solve_poisson_p_order(geom_name: str, elem_name: str, degree: int, n_cells: int = 4):
    """Solve -lap(u) = 2*pi^2*sin(pi*x)*sin(pi*y) on [0,1]^2 for degree p = 1..4."""
    mesh = dsl.Mesh(geom_name)
    V = dsl.FunctionSpace(mesh, degree=degree)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    x = dsl.SpatialCoordinate(mesh)
    f_rhs = 2.0 * (math.pi ** 2) * dsl.sin(math.pi * x[0]) * dsl.sin(math.pi * x[1])
    F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - f_rhs * v * dsl.dx

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        metadata={"quadrature_degree": max(2 * degree + 2, 4)},
        name=f"demo_poisson_{geom_name}",
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"MP_{geom_name}", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    build_unit_square_tri_mesh(mp, n_cells, n_cells, geom_name, elem_name, props)

    for nd in mp.Nodes:
        if nd.X0 < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or nd.Y0 < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
            nd.Fix(KM.TEMPERATURE)
            nd.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=4, rel_tol=1e-13, abs_tol=1e-13).Solve()

    max_err = max(
        abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - math.sin(math.pi * nd.X0) * math.sin(math.pi * nd.Y0))
        for nd in mp.Nodes
    )
    return mp.NumberOfNodes(), max_err


def solve_serendipity_h20_3d():
    """Verify exact quadratic polynomial recovery on 3D 20-node serendipity Hexahedra3D20."""
    mesh = dsl.Mesh("Hexahedra3D20")
    V = dsl.FunctionSpace(mesh, degree=2, family="Serendipity")
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    # u_ex = x^2 + 2*y^2 - z^2 + x*y - y*z + 0.5*z*x -> -lap(u_ex) = -(2 + 4 - 2) = -4
    F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - (-4.0) * v * dsl.dx
    form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE}, metadata={"quadrature_degree": 4}, name="demo_h20")

    model = KM.Model()
    mp = model.CreateModelPart("H20", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)

    ref = KRATOS_LOCAL_COORDS["Hexahedra3D20"]
    node_map = {}
    nid = 1
    eid = 1
    nx = ny = nz = 2
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                conn = []
                for xi, eta, zeta in ref:
                    px = (i + 0.5 * (xi + 1.0)) / nx
                    py = (j + 0.5 * (eta + 1.0)) / ny
                    pz = (k + 0.5 * (zeta + 1.0)) / nz
                    key = (round(px, 10), round(py, 10), round(pz, 10))
                    if key not in node_map:
                        nd = mp.CreateNewNode(nid, px, py, pz)
                        nd.AddDof(KM.TEMPERATURE)
                        node_map[key] = nid
                        nid += 1
                    conn.append(node_map[key])
                mp.CreateNewElement("SandboxElement3D20N", eid, conn, props)
                eid += 1

    def u_ex(px, py, pz):
        return px * px + 2.0 * py * py - pz * pz + px * py - py * pz + 0.5 * pz * px

    for nd in mp.Nodes:
        on_bnd = (
            nd.X0 < 1e-12 or abs(nd.X0 - 1.0) < 1e-12
            or nd.Y0 < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
            or nd.Z0 < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
        )
        if on_bnd:
            nd.Fix(KM.TEMPERATURE)
            nd.SetSolutionStepValue(KM.TEMPERATURE, 0, u_ex(nd.X0, nd.Y0, nd.Z0))

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=4, rel_tol=1e-13, abs_tol=1e-13).Solve()

    max_err = max(abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - u_ex(nd.X0, nd.Y0, nd.Z0)) for nd in mp.Nodes)
    return mp.NumberOfNodes(), max_err


def solve_nurbs_quarter_annulus():
    """Solve Poisson on an exact rational NURBS quarter-annulus and verify O(h^3) convergence."""
    r_in, r_out = 1.0, 2.0

    def u_ex(pt):
        r = math.hypot(float(pt[0]), float(pt[1]))
        theta = math.atan2(float(pt[1]), float(pt[0]))
        return math.sin(math.pi * (r - r_in) / (r_out - r_in)) * math.sin(2.0 * theta)

    def f_rhs(pt):
        # -lap(u) = -(u_rr + u_r/r + u_tt/r^2)
        r = math.hypot(float(pt[0]), float(pt[1]))
        theta = math.atan2(float(pt[1]), float(pt[0]))
        a = math.pi / (r_out - r_in)
        s = math.sin(a * (r - r_in))
        c = math.cos(a * (r - r_in))
        st = math.sin(2.0 * theta)
        lap = (-a * a * s + (a / r) * c - (4.0 / (r * r)) * s) * st
        return -lap

    def compute_l2_error(patch, u_cp):
        xi_q, wt_q = np.polynomial.legendre.leggauss(4)
        uniq_u = np.unique(patch.knots_u)
        uniq_v = np.unique(patch.knots_v)
        err2 = 0.0
        for eu in range(len(uniq_u) - 1):
            u0, u1 = float(uniq_u[eu]), float(uniq_u[eu + 1])
            for ev in range(len(uniq_v) - 1):
                v0, v1 = float(uniq_v[ev]), float(uniq_v[ev + 1])
                jac_par = 0.25 * (u1 - u0) * (v1 - v0)
                for su, wu in zip(xi_q, wt_q):
                    uq = 0.5 * (u1 - u0) * float(su) + 0.5 * (u1 + u0)
                    for sv, wv in zip(xi_q, wt_q):
                        vq = 0.5 * (v1 - v0) * float(sv) + 0.5 * (v1 + v0)
                        gids, R, _ = patch.evaluate_basis(uq, vq)
                        xq, J = patch.map_point(uq, vq)
                        dA = abs(float(np.linalg.det(J))) * jac_par * float(wu) * float(wv)
                        uh = float(R @ u_cp[gids])
                        err2 += (uh - u_ex(xq)) ** 2 * dA
        return math.sqrt(err2)

    spans_list = [3, 6, 12]
    l2_errs = []
    geom_err = 0.0
    finest_patch = None
    finest_u = None

    for n_spans in spans_list:
        patch = make_exact_quarter_annulus_nurbs(r_inner=r_in, r_outer=r_out, n_radial=n_spans, n_angular=n_spans)
        # Verify exact circular geometry on inner (u=0) & outer (u=1) arcs
        for v_param in np.linspace(0.0, 1.0, 25):
            p_in, _ = patch.map_point(0.0, float(v_param))
            p_out, _ = patch.map_point(1.0, float(v_param))
            geom_err = max(geom_err, abs(math.hypot(p_in[0], p_in[1]) - r_in), abs(math.hypot(p_out[0], p_out[1]) - r_out))
        u_cp = patch.solve_poisson(rhs_fn=f_rhs, dirichlet_fn=lambda pt: 0.0)
        l2 = compute_l2_error(patch, u_cp)
        l2_errs.append(l2)
        finest_patch = patch
        finest_u = u_cp

    rates = [math.log2(l2_errs[k] / l2_errs[k + 1]) for k in range(len(l2_errs) - 1)]
    return spans_list, l2_errs, rates, geom_err, finest_patch, finest_u


def main():
    print("=" * 72)
    print("Pure-BSD Higher-Order (P1..P4), 3D Serendipity H20 & Exact IGA NURBS")
    print("=" * 72)

    p_configs = [
        ("P1 (Triangle2D3)", "Triangle2D3", "SandboxElement2D3N", 1),
        ("P2 (Triangle2D6)", "Triangle2D6", "SandboxElement2D6N", 2),
        ("P3 (Triangle2D10)", "Triangle2D10", "SandboxElement2D10N", 3),
        ("P4 (Triangle2D15)", "Triangle2D15", "SandboxElement2D15N", 4),
    ]
    p_results = []
    for label, gname, ename, deg in p_configs:
        ndofs, err = solve_poisson_p_order(gname, ename, deg, n_cells=4)
        p_results.append((label, deg, ndofs, err))
        print(f"  {label:20s} | DOFs = {ndofs:4d} | max nodal error = {err:.3e}")

    h20_ndofs, h20_err = solve_serendipity_h20_3d()
    print(f"  3D H20 Serendipity   | DOFs = {h20_ndofs:4d} | quadratic patch error = {h20_err:.3e}")
    assert h20_err < 1e-11

    spans, nurbs_errs, nurbs_rates, geom_err, patch, u_cp = solve_nurbs_quarter_annulus()
    print(f"  NURBS Quarter-Annulus exact circular boundary error = {geom_err:.3e}")
    for sp, e in zip(spans, nurbs_errs):
        print(f"    NURBS p=2 ({sp:2d}x{sp:2d} spans) | L2 error = {e:.3e}")
    print(f"    Observed L2 convergence rates (expected 3.0): {[round(r, 2) for r in nurbs_rates]}")
    assert geom_err < 1e-13
    assert nurbs_rates[-1] > 2.8

    # Plot 2-panel summary
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))

        # Left: p-refinement error vs degree
        degs = [r[1] for r in p_results]
        errs = [r[3] for r in p_results]
        ax1.semilogy(degs, errs, "o-", lw=2.2, ms=8, color="#1f77b4", label="2D Poisson p-refinement (4x4 tri mesh)")
        for lbl, deg, ndofs, err in p_results:
            ax1.annotate(f"P{deg}\n({ndofs} DOFs)", (deg, err), textcoords="offset points", xytext=(0, 10), ha="center", fontsize=8.5)
        ax1.set_xticks(degs)
        ax1.set_xticklabels(["P1\n(Tri3)", "P2\n(Tri6)", "P3\n(Tri10)", "P4\n(Tri15)"])
        ax1.set_ylabel("Max Nodal Error (log scale)")
        ax1.set_title(f"Exponential p-Convergence (H20 3D patch err = {h20_err:.1e})")
        ax1.grid(True, which="both", alpha=0.35)
        ax1.legend(loc="lower left", fontsize=8.5)

        # Right: Exact rational NURBS quarter-annulus solution contour
        nu_g, nv_g = 35, 45
        uu = np.linspace(0.0, 1.0, nu_g)
        vv = np.linspace(0.0, 1.0, nv_g)
        X = np.zeros((nu_g, nv_g))
        Y = np.zeros((nu_g, nv_g))
        U = np.zeros((nu_g, nv_g))
        for i, ui in enumerate(uu):
            for j, vj in enumerate(vv):
                pt, _ = patch.map_point(float(ui), float(vj))
                gids, R, _ = patch.evaluate_basis(float(ui), float(vj))
                X[i, j], Y[i, j] = pt[0], pt[1]
                U[i, j] = float(R @ u_cp[gids])
        cf = ax2.contourf(X, Y, U, levels=24, cmap="viridis")
        plt.colorbar(cf, ax=ax2, label="u(x, y)")
        th = np.linspace(0.0, 0.5 * math.pi, 100)
        ax2.plot(np.cos(th), np.sin(th), "k-", lw=1.5)
        ax2.plot(2.0 * np.cos(th), 2.0 * np.sin(th), "k-", lw=1.5)
        ax2.set_aspect("equal")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_title(f"Exact NURBS Quarter-Annulus (O(h^{nurbs_rates[-1]:.2f}), arc err {geom_err:.1e})")

        fig.tight_layout()
        out_png = OUT_DIR / "higher_order_and_nurbs.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
