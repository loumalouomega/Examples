"""Pure-BSD Demo: 3D Cut-FEM (Marching Tetrahedra) & 3D Non-Matching Surface Mortar.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + immersed_mortar.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.immersed_mortar import (
    apply_level_set_cut_quadrature_3d,
    link_non_matching_interface_3d,
)
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
)

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_cutfem_3d(gname: str, elem_name: str, n: int = 3):
    """Tilted-plane 3D Cut-FEM Nitsche Poisson on Tetrahedra3D4 or Hexahedra3D8."""
    mesh = dsl.Mesh(gname)
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    gamma = dsl.Constant(mesh, name="gamma")
    x = dsl.SpatialCoordinate(mesh)
    n_vec = dsl.FacetNormal(mesh)
    h = dsl.CellDiameter(mesh)
    u_ex_expr = 2.0 * x[0] - 3.0 * x[1] + 1.5 * x[2] + 0.5

    F = (
        k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
        + (
            -k * dsl.inner(dsl.grad(u), n_vec) * v
            - k * dsl.inner(dsl.grad(v), n_vec) * (u - u_ex_expr)
            + (gamma * k / h) * (u - u_ex_expr) * v
        ) * dsl.ds(1)
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name=f"demo_cutfem3d_{gname}",
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"Cut3D_{gname}", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.0
    props[KM.PENALTY_COEFFICIENT] = 50.0
    create_unit_cube_mesh(mp, n, n, n, gname, elem_name, props)
    for nd in mp.Nodes:
        nd.AddDof(KM.TEMPERATURE)

    phi_fn = lambda px, py, pz: px + 0.25 * py + 0.2 * pz - 0.72
    info = apply_level_set_cut_quadrature_3d(
        mp, phi_fn, geometry_name=gname, interface_subdomain_id=1, properties=props
    )

    inactive = set(info["inactive_node_ids"])
    for nd in mp.Nodes:
        is_inact = int(nd.Id) in inactive
        on_outer = (
            abs(nd.X0) < 1e-12
            or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
            or abs(nd.Z0) < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
        )
        if is_inact or on_outer:
            nd.Fix(KM.TEMPERATURE)
            val = 0.0 if is_inact else (2.0 * nd.X0 - 3.0 * nd.Y0 + 1.5 * nd.Z0 + 0.5)
            nd.SetSolutionStepValue(KM.TEMPERATURE, 0, val)

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    active_pts = []
    active_vals = []
    inact_pts = []
    errs = []
    for nd in mp.Nodes:
        if int(nd.Id) in inactive:
            inact_pts.append((nd.X0, nd.Y0, nd.Z0))
        else:
            val = nd.GetSolutionStepValue(KM.TEMPERATURE, 0)
            ex = 2.0 * nd.X0 - 3.0 * nd.Y0 + 1.5 * nd.Z0 + 0.5
            active_pts.append((nd.X0, nd.Y0, nd.Z0))
            active_vals.append(val)
            errs.append(abs(val - ex))

    return max(errs), info, np.array(active_pts), np.array(active_vals), np.array(inact_pts)


def _build_box(mp, sub, x0, x1, nx, ny, nz, gname, props, nid0, eid0):
    grid = {}
    nid = nid0
    for k in range(nz + 1):
        z = k / nz
        for j in range(ny + 1):
            y = j / ny
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * (i / nx)
                nd = mp.CreateNewNode(nid, x, y, z)
                nd.AddDof(KM.TEMPERATURE)
                sub.AddNode(nd, 0)
                grid[(i, j, k)] = nid
                nid += 1
    eid = eid0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c0, c1, c2, c3 = grid[(i, j, k)], grid[(i + 1, j, k)], grid[(i + 1, j + 1, k)], grid[(i, j + 1, k)]
                c4, c5, c6, c7 = grid[(i, j, k + 1)], grid[(i + 1, j, k + 1)], grid[(i + 1, j + 1, k + 1)], grid[(i, j + 1, k + 1)]
                if gname == "Hexahedra3D8":
                    el = mp.CreateNewElement("SandboxElement3D8N", eid, [c0, c1, c2, c3, c4, c5, c6, c7], props)
                    sub.AddElement(el, 0)
                    eid += 1
                else:
                    for conn in (
                        [c0, c1, c2, c6], [c0, c2, c3, c6], [c0, c3, c7, c6],
                        [c0, c7, c4, c6], [c0, c4, c5, c6], [c0, c5, c1, c6],
                    ):
                        el = mp.CreateNewElement("SandboxElement3D4N", eid, conn, props)
                        sub.AddElement(el, 0)
                        eid += 1
    return nid, eid


def run_non_matching_mortar_3d(gname: str):
    """Couples non-matching 2x2x2 left cube to 3x3x3 right cube across x = 0.5."""
    mesh = dsl.Mesh(gname)
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    gamma = dsl.Constant(mesh, name="gamma")
    n_p = dsl.restrict(dsl.FacetNormal(mesh), "+")
    h_avg = dsl.avg(dsl.CellDiameter(mesh))

    F = (
        k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
        + (
            -k * dsl.inner(dsl.avg(dsl.grad(u)), n_p) * dsl.jump(v)
            - k * dsl.inner(dsl.avg(dsl.grad(v)), n_p) * dsl.jump(u)
            + (gamma * k / h_avg) * dsl.jump(u) * dsl.jump(v)
        ) * dsl.dS
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name=f"demo_mortar3d_{gname}",
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"Mortar3D_{gname}", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.0
    props[KM.PENALTY_COEFFICIENT] = 25.0

    left = mp.CreateSubModelPart("Left")
    right = mp.CreateSubModelPart("Right")
    nid, eid = _build_box(mp, left, 0.0, 0.5, 2, 2, 2, gname, props, 1, 1)
    _build_box(mp, right, 0.5, 1.0, 2, 3, 3, gname, props, nid, eid)

    conds = link_non_matching_interface_3d(
        mp,
        list(left.Elements),
        list(right.Elements),
        geometry_name=gname,
        interface_axis=0,
        interface_coord=0.5,
        normal_sign=1.0,
        properties=props,
    )

    u_ex = lambda px, py, pz: 3.0 * px - 1.5 * py + 2.0 * pz + 1.0
    for nd in mp.Nodes:
        on_outer = (
            abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12
            or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
            or abs(nd.Z0) < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
        )
        if on_outer:
            nd.Fix(KM.TEMPERATURE)
            nd.SetSolutionStepValue(KM.TEMPERATURE, 0, u_ex(nd.X0, nd.Y0, nd.Z0))

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    pts = np.array([[nd.X0, nd.Y0, nd.Z0] for nd in mp.Nodes])
    vals = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE, 0) for nd in mp.Nodes])
    max_err = max(abs(vals[i] - u_ex(*pts[i])) for i in range(len(pts)))
    return max_err, len(conds), pts, vals


def main():
    print("=" * 72)
    print("Pure-BSD 3D Cut-FEM (Marching Tetrahedra) & 3D Non-Matching Mortar")
    print("=" * 72)

    err_cut_tet, info_tet, _, _, _ = run_cutfem_3d("Tetrahedra3D4", "SandboxElement3D4N")
    print(
        f"  3D Cut-FEM Tetrahedra3D4 | in={len(info_tet['inside_elements'])}, "
        f"cut={len(info_tet['cut_elements'])}, out={len(info_tet['outside_elements'])} | max err = {err_cut_tet:.3e}"
    )
    assert err_cut_tet < 1e-11

    err_cut_hex, info_hex, act_pts, act_vals, inact_pts = run_cutfem_3d("Hexahedra3D8", "SandboxElement3D8N")
    print(
        f"  3D Cut-FEM Hexahedra3D8  | in={len(info_hex['inside_elements'])}, "
        f"cut={len(info_hex['cut_elements'])}, out={len(info_hex['outside_elements'])} | max err = {err_cut_hex:.3e}"
    )
    assert err_cut_hex < 1e-11

    err_m_hex, n_cond_hex, m_pts, m_vals = run_non_matching_mortar_3d("Hexahedra3D8")
    print(f"  3D Mortar  Hexahedra3D8  | interface pairs = {n_cond_hex:3d} | max err = {err_m_hex:.3e}")
    assert err_m_hex < 1e-11

    err_m_tet, n_cond_tet, _, _ = run_non_matching_mortar_3d("Tetrahedra3D4")
    print(f"  3D Mortar  Tetrahedra3D4 | interface pairs = {n_cond_tet:3d} | max err = {err_m_tet:.3e}")
    assert err_m_tet < 1e-11

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(12.2, 5.2))
        ax1 = fig.add_subplot(121, projection="3d")
        sc1 = ax1.scatter(act_pts[:, 0], act_pts[:, 1], act_pts[:, 2], c=act_vals, cmap="plasma", s=45, label="Active nodes")
        if len(inact_pts):
            ax1.scatter(inact_pts[:, 0], inact_pts[:, 1], inact_pts[:, 2], c="lightgray", s=22, alpha=0.65, label="Inactive nodes")
        # Draw tilted cut plane x = 0.72 - 0.25*y - 0.2*z
        yy, zz = np.meshgrid(np.linspace(0.0, 1.0, 6), np.linspace(0.0, 1.0, 6))
        xx = 0.72 - 0.25 * yy - 0.2 * zz
        ax1.plot_surface(xx, yy, zz, alpha=0.25, color="cyan")
        fig.colorbar(sc1, ax=ax1, shrink=0.68, label="u")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_zlabel("z")
        ax1.set_title(f"3D Cut-FEM Hex8 (err={err_cut_hex:.1e})")
        ax1.legend(loc="upper left", fontsize=8)

        ax2 = fig.add_subplot(122, projection="3d")
        sc2 = ax2.scatter(m_pts[:, 0], m_pts[:, 1], m_pts[:, 2], c=m_vals, cmap="viridis", s=38)
        yy2, zz2 = np.meshgrid(np.linspace(0.0, 1.0, 4), np.linspace(0.0, 1.0, 4))
        ax2.plot_surface(np.full_like(yy2, 0.5), yy2, zz2, alpha=0.22, color="orange")
        fig.colorbar(sc2, ax=ax2, shrink=0.68, label="u")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_zlabel("z")
        ax2.set_title(f"3D Mortar 2x2x2 vs 3x3x3 Hex8 (err={err_m_hex:.1e})")

        fig.tight_layout()
        out_png = OUT_DIR / "cutfem_mortar_3d.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
