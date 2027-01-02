"""Pure-BSD Demo: H(curl) N1curl Maxwell Curl-Curl & Mixed-Order Taylor-Hood P2-P1 Schur Stokes.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + field_split.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.LinearSolversApplication as LSA
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.field_split import (
    assemble_block_system,
    solve_schur_preconditioned_gmres,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.reference_elements import evaluate_piola_basis

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_hcurl_n1curl_maxwell():
    """Solve curl(curl(E)) + E = f in H(curl) N1curl on Triangle2D6 with automatic mixed-orientation signs."""
    spec = GEOMETRY_SPECS["Triangle2D6"]
    mesh = dsl.Mesh("Triangle2D6")
    x = dsl.SpatialCoordinate(mesh)
    V_nc = dsl.FunctionSpace(mesh, family="N1curl", degree=1)
    E = dsl.Coefficient(V_nc, name="E")
    w = dsl.TestFunction(V_nc, name="w")

    # Exact field E = (2 - 0.5*y, 3 + 0.5*x) -> curl(E) = 1.0 -> curl(curl(E)) = 0
    E_ex = dsl.as_vector([2.0 - 0.5 * x[1], 3.0 + 0.5 * x[0]])
    F_nc = (dsl.curl(E) * dsl.curl(w) + dsl.inner(E, w) - 1.0 * dsl.curl(w) - dsl.inner(E_ex, w)) * dsl.dx

    model = KM.Model()
    mp = model.CreateModelPart("N1curlMaxwell", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    create_unit_square_mesh(mp, 5, 5, "Triangle2D6", "SandboxElement2D6N", props)

    edge_nids = {elem.GetGeometry()[k].Id for elem in mp.Elements for k in spec.basix_to_kratos[3:6]}
    for nid in edge_nids:
        mp.GetNode(nid).AddDof(KM.TEMPERATURE)

    form = SandboxForm(F_nc, unknown=E, variables={E: KM.TEMPERATURE}, metadata={"quadrature_degree": 4}, name="demo_n1curl")
    form.register(mp, properties=props)
    assert form.compile_stats["needs_dof_transform"] is True

    create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    psi_c, _ = evaluate_piola_basis("N1curl", "Triangle2D6", np.array([[1.0 / 3.0, 1.0 / 3.0]]))
    centers = []
    E_vecs = []
    max_err = 0.0
    for elem in mp.Elements:
        geom = elem.GetGeometry()
        v0 = np.array([geom[0].X0, geom[0].Y0])
        v1 = np.array([geom[1].X0, geom[1].Y0])
        v2 = np.array([geom[2].X0, geom[2].Y0])
        J = np.column_stack([v1 - v0, v2 - v0])
        invJT = np.linalg.inv(J).T
        xc = (v0 + v1 + v2) / 3.0
        signs = [1.0 if geom[va].Id < geom[vb].Id else -1.0 for (va, vb) in spec.basix_facets_kratos_verts]
        dofs = np.array([
            signs[e] * geom[spec.basix_to_kratos[3 + e]].GetSolutionStepValue(KM.TEMPERATURE, 0)
            for e in range(3)
        ])
        E_phys = invJT @ (dofs @ psi_c[0])
        E_ref = np.array([2.0 - 0.5 * xc[1], 3.0 + 0.5 * xc[0]])
        max_err = max(max_err, float(np.max(np.abs(E_phys - E_ref))))
        centers.append(xc)
        E_vecs.append(E_phys)

    return max_err, len(edge_nids), np.array(centers), np.array(E_vecs)


def run_taylor_hood_p2_p1_schur_stokes():
    """Mixed-order Taylor-Hood P2-P1 lid-driven cavity Stokes with exact Schur GMRES vs monolithic LU."""
    mesh = dsl.Mesh("Triangle2D6")
    V_u = dsl.FunctionSpace(mesh, degree=2, shape=(2,))
    V_p = dsl.FunctionSpace(mesh, degree=1)
    W = dsl.MixedFunctionSpace(mesh, [V_u, V_p])

    U = dsl.Coefficient(W, name="U")
    Vt = dsl.TestFunction(W, name="Vt")
    u, p = dsl.split(U)
    v, q = dsl.split(Vt)
    mu = dsl.Constant(mesh, name="mu")

    F = (2.0 * mu * dsl.inner(dsl.sym(dsl.grad(u)), dsl.sym(dsl.grad(v))) - p * dsl.div(v) - q * dsl.div(u)) * dsl.dx
    form = SandboxForm(
        F, unknown=U, variables={U: (KM.VELOCITY, KM.PRESSURE)},
        constants={mu: ("Properties", KM.VISCOSITY)},
        name="demo_th_p2p1_stokes",
    )

    model = KM.Model()
    mp = model.CreateModelPart("StokesTH_Demo", 2)
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.CreateNewProperties(1)
    props[KM.VISCOSITY] = 1.0
    n = 5
    grid = create_unit_square_mesh(mp, n, n, "Triangle2D6", "SandboxElement2D6N", props)
    corner_ids = {grid[(2 * i, 2 * j)] for i in range(n + 1) for j in range(n + 1)}

    for nd in mp.Nodes:
        nd.AddDof(KM.VELOCITY_X)
        nd.AddDof(KM.VELOCITY_Y)
        if int(nd.Id) in corner_ids:
            nd.AddDof(KM.PRESSURE)
        if abs(nd.Y0 - 1.0) < 1e-12 and 1e-12 < nd.X0 < 1.0 - 1e-12:
            nd.Fix(KM.VELOCITY_X)
            nd.Fix(KM.VELOCITY_Y)
            nd.SetSolutionStepValue(KM.VELOCITY_X, 0, 1.0)
        elif abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
            nd.Fix(KM.VELOCITY_X)
            nd.Fix(KM.VELOCITY_Y)
    mp.GetNode(grid[(0, 0)]).Fix(KM.PRESSURE)

    form.register(mp, properties=props)

    # 1. Field-split + Schur-complement preconditioned GMRES
    split = form.get_field_split_indices(mp, block_names=["velocity", "pressure"])
    blk_sys = assemble_block_system(form, mp, split)
    assert blk_sys["A_blocks"][1][1].nnz == 0  # Exact zero P-P saddle-point block!
    sol_blocks, gmres_info = solve_schur_preconditioned_gmres(
        blk_sys["A_blocks"], blk_sys["b_blocks"], tol=1e-13, schur_approx="diag_lumped"
    )
    assert gmres_info["converged"]

    # 2. Monolithic Kratos SparseLUSolver reference
    bns = KM.ResidualBasedEliminationBuilderAndSolver(LSA.SparseLUSolver())
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    conv = KM.ResidualCriteria(1e-12, 1e-12)
    conv.SetEchoLevel(0)
    strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, conv, bns, 5, False, True, False)
    strat.SetEchoLevel(0)
    strat.Initialize()
    strat.Check()
    strat.Solve()

    # Compare Schur GMRES free vector vs monolithic Kratos solution
    ref_full = np.zeros(split["total_dofs"], dtype=np.float64)
    for (nid, vname), gid in split["index_map"].items():
        ref_full[int(gid)] = mp.GetNode(int(nid)).GetSolutionStepValue(KM.KratosGlobals.GetVariable(vname), 0)
    u_ref = ref_full[split["blocks"][0]["free_ids"]]
    p_ref = ref_full[split["blocks"][1]["free_ids"]]

    max_diff = max(
        float(np.max(np.abs(sol_blocks[0] - u_ref))),
        float(np.max(np.abs(sol_blocks[1] - p_ref))),
    )
    return mp, split, gmres_info, max_diff


def main():
    print("=" * 74)
    print("Pure-BSD H(curl) N1curl Maxwell & Taylor-Hood P2-P1 Schur-GMRES Stokes")
    print("=" * 74)

    nc_err, n_edges, centers, E_vecs = run_hcurl_n1curl_maxwell()
    print(f"  H(curl) N1curl Maxwell (5x5 Tri6, {n_edges} edge DOFs) | max field err = {nc_err:.3e}")
    assert nc_err < 1e-11

    mp_stokes, split, gmres_info, schur_diff = run_taylor_hood_p2_p1_schur_stokes()
    u_blk, p_blk = split["blocks"]
    print(
        f"  Taylor-Hood P2-P1 Stokes (u_dofs={len(u_blk['all_ids'])}, p_dofs={len(p_blk['all_ids'])}, zero C-block)"
        f" | Schur GMRES iters={gmres_info['iterations']} | max diff vs LU = {schur_diff:.3e}"
    )
    assert schur_diff < 1e-9

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0))

        # Left: N1curl E-field quiver + magnitude
        emag = np.linalg.norm(E_vecs, axis=1)
        q1 = ax1.quiver(centers[:, 0], centers[:, 1], E_vecs[:, 0], E_vecs[:, 1], emag, cmap="plasma", scale=35)
        plt.colorbar(q1, ax=ax1, label="|E|")
        ax1.set_aspect("equal")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_title(f"H(curl) N1curl Maxwell Field (err={nc_err:.1e})")

        # Right: Taylor-Hood P2-P1 cavity speed + quiver
        xs = np.array([nd.X0 for nd in mp_stokes.Nodes])
        ys = np.array([nd.Y0 for nd in mp_stokes.Nodes])
        vx = np.array([nd.GetSolutionStepValue(KM.VELOCITY_X, 0) for nd in mp_stokes.Nodes])
        vy = np.array([nd.GetSolutionStepValue(KM.VELOCITY_Y, 0) for nd in mp_stokes.Nodes])
        spd = np.hypot(vx, vy)
        cf = ax2.tricontourf(xs, ys, spd, levels=22, cmap="viridis")
        ax2.quiver(xs[::2], ys[::2], vx[::2], vy[::2], color="white", scale=8, alpha=0.85)
        plt.colorbar(cf, ax=ax2, label="|u| (velocity)")
        ax2.set_aspect("equal")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_title(f"Taylor-Hood P2-P1 Schur GMRES (vs LU {schur_diff:.1e})")

        fig.tight_layout()
        out_png = OUT_DIR / "n1curl_maxwell_and_taylor_hood_stokes.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
