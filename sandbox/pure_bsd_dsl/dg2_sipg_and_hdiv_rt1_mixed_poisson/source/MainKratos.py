"""Pure BSD-3-Clause SandboxApplication Example:
Non-Standard Finite Element Spaces — Quadratic DG2 SIPG (dS) Poisson & H(div) RT1 Flux Reconstruction.

Showcases two non-CG finite-element formulations running natively in pure-BSD `dsl`:
  1. Quadratic Discontinuous Galerkin (`family="DG", degree=2`) Symmetric Interior Penalty (SIPG)
     Poisson on unshared `Triangle2D6` cells (zero strong Dirichlet fixity; `dS` + `ds` Nitsche),
     verifying optimal O(h^3) convergence on u(x,y) = sin(pi*x)*sin(pi*y).
  2. Divergence-conforming H(div) Raviart-Thomas (`family="RT", degree=1`) flux projection on
     mixed-orientation `Triangle2D6` meshes (automatic edge orientation transforms via
     `form.register`), reconstructing physical vector flux via `reference_elements.evaluate_piola_basis`.

Requires ZERO FEniCSx packages (pure BSD-3-Clause) and generates
`data/dg2_sipg_and_rt1_darcy.png`.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.reference_elements import evaluate_piola_basis


def run_dg2_sipg_mms(n: int):
    mesh = dsl.Mesh("Triangle2D6")
    V = dsl.FunctionSpace(mesh, family="DG", degree=2)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    x = dsl.SpatialCoordinate(mesh)
    n_vec = dsl.FacetNormal(mesh)

    pi_val = float(np.pi)
    u_ex = dsl.sin(pi_val * x[0]) * dsl.sin(pi_val * x[1])
    f_src = 2.0 * (pi_val ** 2) * u_ex
    sigma = 40.0 * n  # penalty scales as O(1/h)

    F = (
        (dsl.inner(dsl.grad(u), dsl.grad(v)) - f_src * v) * dsl.dx
        + (
            -dsl.dot(dsl.avg(dsl.grad(u)), dsl.jump(v, n_vec))
            - dsl.dot(dsl.avg(dsl.grad(v)), dsl.jump(u, n_vec))
            + sigma * dsl.dot(dsl.jump(u, n_vec), dsl.jump(v, n_vec))
        ) * dsl.dS
        + (
            -dsl.dot(dsl.grad(u), n_vec) * v
            - dsl.dot(dsl.grad(v), n_vec) * (u - u_ex)
            + sigma * (u - u_ex) * v
        ) * dsl.ds
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"DG2_{n}", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)

    # Create unshared DG2 Triangle2D6 cells (6 independent nodes per triangle!)
    bnd_sub = mp.CreateSubModelPart("Boundary")
    nid = 1
    eid = 1
    cid = 1
    h = 1.0 / n
    for j in range(n):
        for i in range(n):
            x0, y0 = i * h, j * h
            tri_defs = [
                [(x0, y0), (x0 + h, y0), (x0 + h, y0 + h)],
                [(x0, y0), (x0 + h, y0 + h), (x0, y0 + h)],
            ]
            for v0, v1, v2 in tri_defs:
                m01 = (0.5 * (v0[0] + v1[0]), 0.5 * (v0[1] + v1[1]))
                m12 = (0.5 * (v1[0] + v2[0]), 0.5 * (v1[1] + v2[1]))
                m20 = (0.5 * (v2[0] + v0[0]), 0.5 * (v2[1] + v0[1]))
                pts = [v0, v1, v2, m01, m12, m20]
                nids = []
                for px, py in pts:
                    nd = mp.CreateNewNode(nid, px, py, 0.0)
                    nd.AddDof(KM.TEMPERATURE)
                    nids.append(nid)
                    nid += 1
                mp.CreateNewElement("SandboxElement2D6N", eid, nids, props)
                eid += 1
                # Attach exterior boundary conditions (zero strong Dirichlet fixity!)
                for a, b, m in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
                    pa, pb = pts[a], pts[b]
                    on_bnd = (
                        (abs(pa[0]) < 1e-12 and abs(pb[0]) < 1e-12)
                        or (abs(pa[0] - 1.0) < 1e-12 and abs(pb[0] - 1.0) < 1e-12)
                        or (abs(pa[1]) < 1e-12 and abs(pb[1]) < 1e-12)
                        or (abs(pa[1] - 1.0) < 1e-12 and abs(pb[1] - 1.0) < 1e-12)
                    )
                    if on_bnd:
                        cnids = [nids[a], nids[b], nids[m]]
                        bnd_sub.AddNodes(cnids)
                        bnd_sub.CreateNewCondition("SandboxCondition2D3N", cid, cnids, props)
                        cid += 1

    form = SandboxForm(
        F, unknown=u, variables={u: KM.TEMPERATURE},
        metadata={"quadrature_degree": 4},
        name=f"demo_dg2_sipg_n{n}",
    )
    form.register(mp, properties=props, boundary_sub_model_parts={-1: bnd_sub}, link_interior_facets=True)
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
    strat.Solve()

    # RMS nodal error across all unshared DG2 nodes
    sq = [
        (nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - np.sin(np.pi * nd.X0) * np.sin(np.pi * nd.Y0)) ** 2
        for nd in mp.Nodes
    ]
    return float(np.sqrt(np.mean(sq)))


def run_rt1_flux_projection(n: int = 5):
    spec = GEOMETRY_SPECS["Triangle2D6"]
    mesh = dsl.Mesh("Triangle2D6")
    x = dsl.SpatialCoordinate(mesh)
    V_rt = dsl.FunctionSpace(mesh, family="RT", degree=1)
    q = dsl.Coefficient(V_rt, name="q")
    w = dsl.TestFunction(V_rt, name="w")

    # Exact H(div) RT1 radial source field: q(x,y) = (1.2 + 0.5*x, -0.4 + 0.5*y), div(q) = 1.0
    q_ex = dsl.as_vector([1.2 + 0.5 * x[0], -0.4 + 0.5 * x[1]])
    F_rt = (
        dsl.inner(q, w) + dsl.div(q) * dsl.div(w)
        - dsl.inner(q_ex, w) - 1.0 * dsl.div(w)
    ) * dsl.dx

    model = KM.Model()
    mp = model.CreateModelPart("RT1Flux", 2)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.CreateNewProperties(1)
    create_unit_square_mesh(mp, n, n, "Triangle2D6", "SandboxElement2D6N", props)

    # RT1 DOFs live exclusively on the 3 edge-midpoint nodes of each Triangle2D6
    edge_nids = {elem.GetGeometry()[k].Id for elem in mp.Elements for k in spec.basix_to_kratos[3:6]}
    for nid in edge_nids:
        mp.GetNode(nid).AddDof(KM.PRESSURE)

    form = SandboxForm(
        F_rt, unknown=q, variables={q: KM.PRESSURE},
        metadata={"quadrature_degree": 4},
        name="demo_rt1_flux",
    )
    form.register(mp, properties=props)  # auto-applies edge orientation signs!
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Solve()

    # Reconstruct physical RT1 vector flux at each element centroid via contravariant Piola transform
    cx_list, cy_list, qx_list, qy_list = [], [], [], []
    max_err = 0.0
    xi_c = np.array([[1.0 / 3.0, 1.0 / 3.0]])
    phi_c, _ = evaluate_piola_basis("RT", "Triangle2D6", xi_c)

    for elem in mp.Elements:
        geom = elem.GetGeometry()
        X0 = np.array([geom[0].X0, geom[0].Y0])
        X1 = np.array([geom[1].X0, geom[1].Y0])
        X2 = np.array([geom[2].X0, geom[2].Y0])
        J = np.column_stack([X1 - X0, X2 - X0])
        detJ = float(np.linalg.det(J))
        signs = [1.0 if geom[va].Id < geom[vb].Id else -1.0 for (va, vb) in spec.basix_facets_kratos_verts]
        dofs = np.array([
            signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.PRESSURE, 0)
            for e in range(3)
        ])
        q_vec = (J @ (dofs @ phi_c[0])) / detJ

        xc = (X0 + X1 + X2) / 3.0
        q_exact = np.array([1.2 + 0.5 * xc[0], -0.4 + 0.5 * xc[1]])
        max_err = max(max_err, float(np.linalg.norm(q_vec - q_exact)))
        cx_list.append(xc[0]); cy_list.append(xc[1])
        qx_list.append(q_vec[0]); qy_list.append(q_vec[1])

    return max_err, np.array(cx_list), np.array(cy_list), np.array(qx_list), np.array(qy_list)


def main():
    ns = [2, 4, 8]
    hs = [1.0 / n for n in ns]
    dg_errs = []
    for n in ns:
        err = run_dg2_sipg_mms(n)
        dg_errs.append(err)
        print(f"DG2 SIPG {n}x{n} (unshared nodes, zero strong BCs) | RMS error = {err:.3e}")
    rates = [np.log(dg_errs[i] / dg_errs[i + 1]) / np.log(hs[i] / hs[i + 1]) for i in range(len(ns) - 1)]
    print(f"DG2 SIPG observed convergence rates: {[round(float(r), 2) for r in rates]}")

    rt_err, cx, cy, qx, qy = run_rt1_flux_projection(n=5)
    print(f"H(div) RT1 mixed-orientation flux reconstruction | max |q_h - q_ex| = {rt_err:.3e}")

    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), dpi=150)

    ax1.loglog(hs, dg_errs, "o-", color="#1f77b4", lw=2.2, ms=7, label="Pure-BSD DG2 SIPG (`dS`)")
    h_arr = np.array(hs)
    ax1.loglog(h_arr, dg_errs[0] * (h_arr / h_arr[0]) ** 3, "k--", lw=1.4, label=r"$O(h^3)$ optimal")
    ax1.invert_xaxis()
    ax1.set_xlabel("Mesh size $h$")
    ax1.set_ylabel("RMS Error")
    ax1.set_title(f"DG2 SIPG Poisson Convergence (rates: {rates[0]:.2f}, {rates[1]:.2f})")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend()

    mag = np.hypot(qx, qy)
    qv = ax2.quiver(cx, cy, qx, qy, mag, cmap="viridis", scale=14.0, width=0.006)
    ax2.set_aspect("equal")
    ax2.set_xlim(-0.02, 1.02)
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title(f"H(div) RT1 Reconstructed Flux\n(max err = {rt_err:.2e}, mixed orientations)")
    fig.colorbar(qv, ax=ax2, label=r"$|\mathbf{q}|$")

    fig.tight_layout()
    out_png = data_dir / "dg2_sipg_and_rt1_darcy.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
