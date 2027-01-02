"""Pure-BSD Demo: 1D P3/P4 Curves, 2D/3D Serendipity Q8 Manifold & 3D Curved NURBS Shell.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + iga_nurbs.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import math
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.iga_nurbs import NURBSPatch2D
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy
from KratosMultiphysics.SandboxApplication.reference_elements import KRATOS_LOCAL_COORDS

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_1d_p3_p4_tilted_curves():
    """Solve -u''(s) = (pi/L)^2 sin(pi*s/L) on a tilted 2D line of length L=5 with Line2D4 (P3) & Line2D5 (P4)."""
    L = 5.0
    results = {}
    for gname, ename, deg in (("Line2D4", "SandboxElement2D4N_1D", 3), ("Line2D5", "SandboxElement2D5N_1D", 4)):
        # Verify registered element name from geometry_maps
        from KratosMultiphysics.SandboxApplication.geometry_maps import ALL_GEOMETRY_SPECS
        ename = ALL_GEOMETRY_SPECS[gname].kratos_element_name

        mesh = dsl.Mesh(gname)
        V = dsl.FunctionSpace(mesh, degree=deg)
        u = dsl.Coefficient(V, name="u")
        v = dsl.TestFunction(V, name="v")
        x = dsl.SpatialCoordinate(mesh)
        # s = 0.6*x + 0.8*y along unit direction (0.6, 0.8)
        s_expr = 0.6 * x[0] + 0.8 * x[1]
        f_rhs = ((math.pi / L) ** 2) * dsl.sin(math.pi * s_expr / L)
        F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - f_rhs * v * dsl.dx
        form = SandboxForm(
            F, unknown=u, variables={u: KM.TEMPERATURE},
            metadata={"quadrature_degree": 2 * deg + 2},
            name=f"demo_1d_{gname}",
        )

        model = KM.Model()
        mp = model.CreateModelPart(f"Curve_{gname}", 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.CreateNewProperties(1)
        ref = KRATOS_LOCAL_COORDS[gname][:, 0]
        n_el = 3
        node_map = {}
        nid = 1
        for e in range(n_el):
            s0, s1 = L * e / n_el, L * (e + 1) / n_el
            conn = []
            for xi in ref:
                sv = 0.5 * (1.0 - xi) * s0 + 0.5 * (1.0 + xi) * s1
                key = round(float(sv), 10)
                if key not in node_map:
                    nd = mp.CreateNewNode(nid, 0.6 * sv, 0.8 * sv, 0.0)
                    nd.AddDof(KM.TEMPERATURE)
                    node_map[key] = nid
                    nid += 1
                conn.append(node_map[key])
            mp.CreateNewElement(ename, e + 1, conn, props)

        for nd in mp.Nodes:
            sv = 0.6 * nd.X0 + 0.8 * nd.Y0
            if sv < 1e-12 or abs(sv - L) < 1e-12:
                nd.Fix(KM.TEMPERATURE)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

        form.register(mp, properties=props)
        create_newton_raphson_strategy(mp, max_iterations=4, rel_tol=1e-13, abs_tol=1e-13).Solve()
        max_err = max(
            abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - math.sin(math.pi * (0.6 * nd.X0 + 0.8 * nd.Y0) / L))
            for nd in mp.Nodes
        )
        results[gname] = (mp.NumberOfNodes(), max_err)
    return results


def run_q8_serendipity_cantilever_elasticity():
    """2D Quadrilateral2D8 serendipity cantilever bending with VON_MISES_STRESS post-processing."""
    mesh = dsl.Mesh("Quadrilateral2D8")
    V = dsl.FunctionSpace(mesh, degree=2, family="Serendipity", shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    body = dsl.as_vector([0.0, -50.0])
    F = dsl.inner(sigma, eps_v) * dsl.dx - dsl.inner(body, v) * dsl.dx

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
        postprocess={SMA.VON_MISES_STRESS: dsl.von_mises(sigma)},
        metadata={"quadrature_degree": 4},
        name="demo_q8_cantilever",
    )

    model = KM.Model()
    mp = model.CreateModelPart("Q8Cantilever", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 2.0e5
    props[KM.POISSON_RATIO] = 0.25

    ref = KRATOS_LOCAL_COORDS["Quadrilateral2D8"]
    nx, ny = 8, 2
    Lx, Ly = 4.0, 1.0
    node_map = {}
    nid = 1
    eid = 1
    for j in range(ny):
        for i in range(nx):
            conn = []
            for xi, eta in ref:
                px = Lx * (i + 0.5 * (xi + 1.0)) / nx
                py = Ly * (j + 0.5 * (eta + 1.0)) / ny
                key = (round(float(px), 10), round(float(py), 10))
                if key not in node_map:
                    nd = mp.CreateNewNode(nid, px, py, 0.0)
                    nd.AddDof(KM.DISPLACEMENT_X)
                    nd.AddDof(KM.DISPLACEMENT_Y)
                    node_map[key] = nid
                    nid += 1
                conn.append(node_map[key])
            mp.CreateNewElement("SandboxElement2D8N", eid, conn, props)
            eid += 1

    for nd in mp.Nodes:
        if nd.X0 < 1e-12:
            nd.Fix(KM.DISPLACEMENT_X)
            nd.Fix(KM.DISPLACEMENT_Y)

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    # Evaluate elemental GP average von Mises stress
    pi = mp.ProcessInfo
    elem_centers = []
    elem_vm = []
    for elem in mp.Elements:
        vm_gps = elem.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, pi)
        geom = elem.GetGeometry()
        cx = sum(n.X0 + 8.0 * n.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for n in geom) / len(geom)
        cy = sum(n.Y0 + 8.0 * n.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for n in geom) / len(geom)
        elem_centers.append((cx, cy))
        elem_vm.append(float(np.mean(vm_gps)))

    tip_uy = min(nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for nd in mp.Nodes)
    return mp, tip_uy, np.array(elem_centers), np.array(elem_vm)


def run_q3d8_serendipity_curved_manifold():
    """3D curved cylindrical manifold Laplace-Beltrami on Quadrilateral3D8 (8-node serendipity surface)."""
    mesh = dsl.Mesh("Quadrilateral3D8")
    V = dsl.FunctionSpace(mesh, degree=2, family="Serendipity")
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    # Cylinder x = R cos(theta), y = R sin(theta), z in [0, 1], R = 1:
    # u_ex = z^2 + 0.5*z -> -lap_Gamma(u_ex) = -2.0 (exact on curved 3D cylinder!)
    F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - (-2.0) * v * dsl.dx
    form = SandboxForm(
        F, unknown=u, variables={u: KM.TEMPERATURE},
        metadata={"quadrature_degree": 4},
        name="demo_q3d8_manifold",
    )

    model = KM.Model()
    mp = model.CreateModelPart("Q3D8Manifold", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    ref = KRATOS_LOCAL_COORDS["Quadrilateral3D8"]
    n_th, n_z = 6, 4
    th_max = 0.5 * math.pi
    node_map = {}
    nid = 1
    eid = 1
    for j in range(n_z):
        for i in range(n_th):
            conn = []
            for xi, eta in ref:
                th = th_max * (i + 0.5 * (xi + 1.0)) / n_th
                zv = (j + 0.5 * (eta + 1.0)) / n_z
                key = (round(float(th), 10), round(float(zv), 10))
                if key not in node_map:
                    nd = mp.CreateNewNode(nid, math.cos(th), math.sin(th), zv)
                    nd.AddDof(KM.TEMPERATURE)
                    node_map[key] = nid
                    nid += 1
                conn.append(node_map[key])
            mp.CreateNewElement("SandboxElement3D8N", eid, conn, props)
            eid += 1

    for nd in mp.Nodes:
        if nd.Z0 < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12:
            nd.Fix(KM.TEMPERATURE)
            nd.SetSolutionStepValue(KM.TEMPERATURE, 0, nd.Z0 ** 2 + 0.5 * nd.Z0)

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=4, rel_tol=1e-13, abs_tol=1e-13).Solve()
    max_err = max(
        abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - (nd.Z0 ** 2 + 0.5 * nd.Z0))
        for nd in mp.Nodes
    )
    return mp.NumberOfNodes(), max_err


def run_3d_curved_nurbs_saddle_laplace_beltrami():
    """Solve Laplace-Beltrami on a 3D curved B-spline/NURBS hyperbolic paraboloid (saddle shell) in R^3."""
    # Degree (2, 2) 3D surface patch on [-1, 1]^2 with z(x, y) = 0.35 * (x^2 - y^2)
    ku = np.array([0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0], dtype=np.float64)
    kv = np.array([0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0], dtype=np.float64)
    nu = len(ku) - 3
    nv = len(kv) - 3
    # Greville abscissae map [-1, 1] linearly in x, y and quadratically in z
    gu = np.array([np.mean(ku[i + 1 : i + 3]) for i in range(nu)])
    gv = np.array([np.mean(kv[j + 1 : j + 3]) for j in range(nv)])

    ctrl = np.zeros((nu, nv, 3), dtype=np.float64)
    weights = np.ones((nu, nv), dtype=np.float64)
    for i in range(nu):
        for j in range(nv):
            x_c = 2.0 * gu[i] - 1.0
            y_c = 2.0 * gv[j] - 1.0
            ctrl[i, j] = [x_c, y_c, 0.35 * (x_c * x_c - y_c * y_c)]

    patch = NURBSPatch2D(2, 2, ku, kv, ctrl, weights)
    # Solve -lap_Gamma(u) = 4.0 on curved saddle with u = 0 on boundary
    u_cp = patch.solve_poisson(rhs_fn=lambda pt: 4.0, dirichlet_fn=lambda pt: 0.0)
    # Also verify exact linear constant-gradient Laplace-Beltrami recovery for u = 1.0 -> err = 0
    u_const = patch.solve_poisson(rhs_fn=lambda pt: 0.0, dirichlet_fn=lambda pt: 2.5)
    const_err = float(np.max(np.abs(u_const - 2.5)))
    return patch, u_cp, const_err


def main():
    print("=" * 74)
    print("Pure-BSD 1D P3/P4 Curves, 2D/3D Serendipity Q8 & 3D Curved NURBS Shell")
    print("=" * 74)

    res_1d = run_1d_p3_p4_tilted_curves()
    for gname, (ndofs, err) in res_1d.items():
        print(f"  1D {gname:8s} tilted curve | DOFs = {ndofs:3d} | max err = {err:.3e}")
    assert res_1d["Line2D4"][1] < 1e-3
    assert res_1d["Line2D5"][1] < 1e-4
    assert res_1d["Line2D5"][1] < 0.15 * res_1d["Line2D4"][1]

    mp_q8, tip_uy, elem_c, elem_vm = run_q8_serendipity_cantilever_elasticity()
    print(f"  2D Q8 Serendipity cantilever | DOFs = {2 * mp_q8.NumberOfNodes():3d} | tip u_y = {tip_uy:.6f} | max VM = {np.max(elem_vm):.2f}")

    q3d8_n, q3d8_err = run_q3d8_serendipity_curved_manifold()
    print(f"  3D Q3D8 curved cylinder manifold | nodes = {q3d8_n:3d} | Laplace-Beltrami err = {q3d8_err:.3e}")
    assert q3d8_err < 1e-11

    patch3d, u_cp, const_err = run_3d_curved_nurbs_saddle_laplace_beltrami()
    print(f"  3D Curved NURBS Saddle Shell ({patch3d.nu}x{patch3d.nv} ctrl pts) | max u = {np.max(u_cp):.4f} | const patch err = {const_err:.3e}")
    assert const_err < 1e-13

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(12.6, 5.0))

        # Left: 2D Q8 Serendipity cantilever (deformed) colored by von Mises stress
        ax1 = fig.add_subplot(121)
        scale = 8.0
        xs = np.array([nd.X0 + scale * nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for nd in mp_q8.Nodes])
        ys = np.array([nd.Y0 + scale * nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for nd in mp_q8.Nodes])
        umag = np.array([
            math.hypot(nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0), nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0))
            for nd in mp_q8.Nodes
        ])
        sc1 = ax1.tricontourf(xs, ys, umag, levels=20, cmap="magma")
        ax1.scatter(elem_c[:, 0], elem_c[:, 1], c=elem_vm, cmap="viridis", s=55, edgecolor="white", lw=0.6, label="Elem GP von Mises")
        plt.colorbar(sc1, ax=ax1, label="|u| (displacement)")
        ax1.set_aspect("equal")
        ax1.set_xlabel("x (8x deformed)")
        ax1.set_ylabel("y (8x deformed)")
        ax1.set_title(f"Q8 Serendipity Cantilever (1D P4 err={res_1d['Line2D5'][1]:.1e}, Q3D8={q3d8_err:.1e})")
        ax1.legend(loc="lower left", fontsize=8)

        # Right: 3D Curved NURBS Saddle Shell colored by Laplace-Beltrami solution u
        ax2 = fig.add_subplot(122, projection="3d")
        ng = 32
        uu = np.linspace(0.0, 1.0, ng)
        vv = np.linspace(0.0, 1.0, ng)
        X, Y, Z, U = np.zeros((ng, ng)), np.zeros((ng, ng)), np.zeros((ng, ng)), np.zeros((ng, ng))
        for i, ui in enumerate(uu):
            for j, vj in enumerate(vv):
                pt, _ = patch3d.map_point(float(ui), float(vj))
                gids, R, _ = patch3d.evaluate_basis(float(ui), float(vj))
                X[i, j], Y[i, j], Z[i, j] = pt[0], pt[1], pt[2]
                U[i, j] = float(R @ u_cp[gids])
        norm_u = (U - U.min()) / max(U.max() - U.min(), 1e-12)
        surf = ax2.plot_surface(X, Y, Z, facecolors=plt.cm.viridis(norm_u), rstride=1, cstride=1, antialiased=True, shade=False)
        mappable = plt.cm.ScalarMappable(cmap="viridis")
        mappable.set_array(U)
        fig.colorbar(mappable, ax=ax2, shrink=0.68, label="u on 3D NURBS shell")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_zlabel("z")
        ax2.set_title("3D Curved NURBS Saddle (Laplace-Beltrami)")

        fig.tight_layout()
        out_png = OUT_DIR / "serendipity_and_curved_nurbs_shell.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
