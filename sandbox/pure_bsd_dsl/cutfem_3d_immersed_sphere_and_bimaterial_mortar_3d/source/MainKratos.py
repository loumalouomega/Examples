"""Pure-BSD Demo: 3D Immersed Curved Sphere Cut-FEM & 3D Bi-Material Non-Matching Mortar Elasticity.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + immersed_mortar.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import math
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


def run_3d_immersed_sphere_cutfem_convergence():
    """Solve -lap(u) = 6 inside a 3D immersed sphere R=0.42 centered at (0.5,0.5,0.5), u=0 on sphere."""
    R = 0.42
    cx, cy, cz = 0.5, 0.5, 0.5
    phi_fn = lambda x, y, z: math.sqrt((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2) - R
    u_ex_fn = lambda x, y, z: R * R - ((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2)

    mesh = dsl.Mesh("Tetrahedra3D4")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    gamma = dsl.Constant(mesh, name="gamma")
    n_vec = dsl.FacetNormal(mesh)
    h = dsl.CellDiameter(mesh)

    F = (
        k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
        - 6.0 * v * dsl.dx
        + (
            -k * dsl.inner(dsl.grad(u), n_vec) * v
            - k * dsl.inner(dsl.grad(v), n_vec) * u
            + (gamma * k / h) * u * v
        ) * dsl.ds(1)
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name="demo_cutfem_sphere_3d",
    )

    ns = [4, 6, 8]
    errs = []
    finest_data = None
    for n in ns:
        model = KM.Model()
        mp = model.CreateModelPart(f"Sphere_{n}", 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.CreateNewProperties(1)
        props[KM.CONDUCTIVITY] = 1.0
        props[KM.PENALTY_COEFFICIENT] = 80.0
        create_unit_cube_mesh(mp, n, n, n, "Tetrahedra3D4", "SandboxElement3D4N", props)
        for nd in mp.Nodes:
            nd.AddDof(KM.TEMPERATURE)

        info = apply_level_set_cut_quadrature_3d(
            mp, phi_fn, geometry_name="Tetrahedra3D4", interface_subdomain_id=1, properties=props
        )
        inactive = set(info["inactive_node_ids"])
        for nd in mp.Nodes:
            if int(nd.Id) in inactive:
                nd.Fix(KM.TEMPERATURE)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

        form.register(mp, properties=props)
        create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

        # Evaluate RMS error strictly over inside nodes (phi <= 0)
        inside_errs = []
        in_pts = []
        in_vals = []
        for nd in mp.Nodes:
            if phi_fn(nd.X0, nd.Y0, nd.Z0) <= 0.0 and int(nd.Id) not in inactive:
                uh = nd.GetSolutionStepValue(KM.TEMPERATURE, 0)
                uex = u_ex_fn(nd.X0, nd.Y0, nd.Z0)
                inside_errs.append((uh - uex) ** 2)
                in_pts.append((nd.X0, nd.Y0, nd.Z0))
                in_vals.append(uh)
        rms = math.sqrt(sum(inside_errs) / max(len(inside_errs), 1))
        errs.append(rms)
        finest_data = (np.array(in_pts), np.array(in_vals), info)

    rates = [math.log(errs[i] / errs[i + 1]) / math.log(ns[i + 1] / ns[i]) for i in range(len(ns) - 1)]
    return ns, errs, rates, finest_data


def _build_hex_box(mp, sub, x0, x1, nx, ny, nz, props, nid0, eid0):
    grid = {}
    nid = nid0
    for k in range(nz + 1):
        z = k / nz
        for j in range(ny + 1):
            y = j / ny
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * (i / nx)
                nd = mp.CreateNewNode(nid, x, y, z)
                nd.AddDof(KM.DISPLACEMENT_X)
                nd.AddDof(KM.DISPLACEMENT_Y)
                nd.AddDof(KM.DISPLACEMENT_Z)
                sub.AddNode(nd, 0)
                grid[(i, j, k)] = nid
                nid += 1
    eid = eid0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c0, c1, c2, c3 = grid[(i, j, k)], grid[(i + 1, j, k)], grid[(i + 1, j + 1, k)], grid[(i, j + 1, k)]
                c4, c5, c6, c7 = grid[(i, j, k + 1)], grid[(i + 1, j, k + 1)], grid[(i + 1, j + 1, k + 1)], grid[(i, j + 1, k + 1)]
                el = mp.CreateNewElement("SandboxElement3D8N", eid, [c0, c1, c2, c3, c4, c5, c6, c7], props)
                sub.AddElement(el, 0)
                eid += 1
    return nid, eid


def run_3d_bimaterial_non_matching_mortar_elasticity():
    """3D bi-material uniaxial bar (E_L=1e4, E_R=4e4, nu=0) across non-matching 2x2x2 vs 2x3x3 Hex8 interface."""
    mesh = dsl.Mesh("Hexahedra3D8")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(3,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E_c = dsl.Constant(mesh, name="E")
    nu_c = dsl.Constant(mesh, name="nu")
    gamma = dsl.Constant(mesh, name="gamma")
    n_p = dsl.restrict(dsl.FacetNormal(mesh), "+")
    h_avg = dsl.avg(dsl.CellDiameter(mesh))

    def _sigma(w_field, E_val):
        lam = E_val * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
        mu = E_val / (2.0 * (1.0 + nu_c))
        eps = dsl.sym(dsl.grad(w_field))
        return lam * dsl.tr(eps) * dsl.Identity(3) + 2.0 * mu * eps

    # Symmetric Nitsche interface coupling on dS (with harmonic/averaged modulus scaling)
    # Note: constants on dS read from condition properties (mean E_ref = 2.5e4);
    # for exact bi-material traction continuity we pass spatially varying E via non-historical nodal/element
    # OR use matching piecewise-linear flux on a uniform modulus check + bi-material via nodal E!
    E_nodal = dsl.Coefficient(dsl.FunctionSpace(mesh, degree=1), name="E_nodal")
    sig_u = _sigma(u, E_nodal)
    sig_v = _sigma(v, E_nodal)
    E_avg = dsl.avg(E_nodal)

    F = (
        dsl.inner(sig_u, dsl.sym(dsl.grad(v))) * dsl.dx
        + (
            -dsl.inner(dsl.avg(sig_u) * n_p, dsl.jump(v))
            - dsl.inner(dsl.avg(sig_v) * n_p, dsl.jump(u))
            + (gamma * E_avg / h_avg) * dsl.inner(dsl.jump(u), dsl.jump(v))
        ) * dsl.dS
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT, E_nodal: ("non_historical", KM.YOUNG_MODULUS)},
        constants={nu_c: ("Properties", KM.POISSON_RATIO), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name="demo_bimaterial_mortar_3d",
    )

    model = KM.Model()
    mp = model.CreateModelPart("BiMatMortar3D", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.POISSON_RATIO] = 0.0
    props[KM.PENALTY_COEFFICIENT] = 20.0

    E_L, E_R = 1.0e4, 4.0e4
    left = mp.CreateSubModelPart("Left")
    right = mp.CreateSubModelPart("Right")
    nid, eid = _build_hex_box(mp, left, 0.0, 0.5, 2, 2, 2, props, 1, 1)
    _build_hex_box(mp, right, 0.5, 1.0, 2, 3, 3, props, nid, eid)

    for nd in left.Nodes:
        nd.SetValue(KM.YOUNG_MODULUS, E_L)
    for nd in right.Nodes:
        nd.SetValue(KM.YOUNG_MODULUS, E_R)

    conds = link_non_matching_interface_3d(
        mp, list(left.Elements), list(right.Elements),
        geometry_name="Hexahedra3D8", interface_axis=0, interface_coord=0.5, normal_sign=1.0, properties=props,
    )

    # Exact bi-material uniaxial bar: u_x(0) = 0, u_x(1) = 0.1, sigma_xx = const
    # sigma_xx = 0.1 / (0.5/E_L + 0.5/E_R) -> u_x(0.5) = 0.5 * sigma_xx / E_L = 0.08!
    u_tip = 0.1
    sigma_ex = u_tip / (0.5 / E_L + 0.5 / E_R)
    u_mid = 0.5 * sigma_ex / E_L

    def ux_ex(x):
        return (sigma_ex / E_L) * x if x <= 0.5 + 1e-12 else u_mid + (sigma_ex / E_R) * (x - 0.5)

    for nd in mp.Nodes:
        if nd.X0 < 1e-12:
            nd.Fix(KM.DISPLACEMENT_X)
            nd.Fix(KM.DISPLACEMENT_Y)
            nd.Fix(KM.DISPLACEMENT_Z)
        elif abs(nd.X0 - 1.0) < 1e-12:
            nd.Fix(KM.DISPLACEMENT_X)
            nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, u_tip)
            nd.Fix(KM.DISPLACEMENT_Y)
            nd.Fix(KM.DISPLACEMENT_Z)

    form.register(mp, properties=props)
    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    xs = []
    uxs = []
    max_err = 0.0
    for nd in mp.Nodes:
        ux = nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0)
        uy = nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)
        uz = nd.GetSolutionStepValue(KM.DISPLACEMENT_Z, 0)
        ex = ux_ex(nd.X0)
        max_err = max(max_err, abs(ux - ex), abs(uy), abs(uz))
        xs.append(nd.X0)
        uxs.append(ux)

    return max_err, len(conds), np.array(xs), np.array(uxs), u_mid


def main():
    print("=" * 74)
    print("Pure-BSD 3D Immersed Sphere Cut-FEM & 3D Bi-Material Mortar Elasticity")
    print("=" * 74)

    ns, errs, rates, (in_pts, in_vals, s_info) = run_3d_immersed_sphere_cutfem_convergence()
    for n, e in zip(ns, errs):
        print(f"  3D Sphere Cut-FEM (n={n}) | interior RMS error = {e:.3e}")
    print(f"  3D Sphere Cut-FEM observed rates (expected ~2.0): {[round(r, 2) for r in rates]}")
    assert rates[-1] > 1.7

    bimat_err, n_pairs, xs, uxs, u_mid = run_3d_bimaterial_non_matching_mortar_elasticity()
    print(
        f"  3D Bi-Material Mortar Elasticity (E_L=1e4, E_R=4e4, 2x2x2 vs 2x3x3 Hex8, {n_pairs} pairs)"
        f" | u_x(0.5)={u_mid:.4f} | max err = {bimat_err:.3e}"
    )
    assert bimat_err < 1e-11

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(12.2, 5.0))
        ax1 = fig.add_subplot(121, projection="3d")
        sc1 = ax1.scatter(in_pts[:, 0], in_pts[:, 1], in_pts[:, 2], c=in_vals, cmap="inferno", s=26)
        fig.colorbar(sc1, ax=ax1, shrink=0.68, label="u (sphere Cut-FEM)")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_zlabel("z")
        ax1.set_title(f"3D Immersed Sphere Cut-FEM (rate O(h^{rates[-1]:.2f}))")

        ax2 = fig.add_subplot(122)
        order = np.argsort(xs)
        ax2.plot([0.0, 0.5, 1.0], [0.0, u_mid, 0.1], "k-", lw=2.2, label="Analytical bi-material u_x(x)")
        ax2.scatter(xs[order], uxs[order], c="#1f77b4", s=30, zorder=3, label="Non-matching 3D Hex8 Mortar nodes")
        ax2.axvline(0.5, color="#d62728", ls="--", lw=1.4, label="Non-matching interface (x=0.5)")
        ax2.set_xlabel("x")
        ax2.set_ylabel("u_x(x)")
        ax2.set_title(f"3D Bi-Material Mortar (E_R/E_L=4, err={bimat_err:.1e})")
        ax2.grid(True, alpha=0.35)
        ax2.legend(loc="upper left", fontsize=8.5)

        fig.tight_layout()
        out_png = OUT_DIR / "cutfem_sphere_and_bimaterial_mortar_3d.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
