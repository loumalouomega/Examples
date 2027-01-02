"""Pure BSD-3-Clause SandboxApplication Example:
3D Curved Embedded Surface PDE — Laplace-Beltrami Equation on a Half-Cylinder Manifold.

Uses quadratic curved `Quadrilateral3D9` (`SandboxElementQuad3D9N`) surface elements and
`Line3D3` (`SandboxConditionLine3D3N`) co-normal Neumann boundary conditions (`ds(1)`),
with Kratos SandboxApplication's unified first-fundamental-form metric g = J^T J.

Exact solution on unit half-cylinder x(theta, z) = (cos(theta), sin(theta), z):
  u(theta, z) = sin(theta) * (1 + z^2) = y * (1 + z^2)
  -Delta_Gamma u + u = 2 * y * z^2
  du/dn_Gamma|_{z=1} = 2 * y  (ds(1)),  du/dn_Gamma|_{z=0} = 0 (natural),  u|_{theta=0,pi} = 0.

Requires ZERO FEniCSx packages (pure BSD-3-Clause) and generates
`data/surface_laplace_beltrami_3d.png`.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy


def solve_cylinder_q9(n_theta: int, n_z: int):
    mesh = dsl.Mesh("Quadrilateral3D9")
    V = dsl.FunctionSpace(mesh, degree=2)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    x = dsl.SpatialCoordinate(mesh)

    f_src = 2.0 * x[1] * (x[2] ** 2)
    g_top = 2.0 * x[1]
    F = (
        (dsl.inner(dsl.grad(u), dsl.grad(v)) + u * v - f_src * v) * dsl.dx
        - g_top * v * dsl.ds(1)
    )

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        metadata={"quadrature_degree": 6},
        name="surface_lb_cylinder_q9",
    )

    model = KM.Model()
    mp = model.CreateModelPart("CylinderQ9", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    top_sub = mp.CreateSubModelPart("TopRim")

    # Build curved Q9 grid on theta in [0, pi], z in [0, 1]
    grid = {}
    nid = 1
    for j in range(2 * n_z + 1):
        z = j / (2 * n_z)
        for i in range(2 * n_theta + 1):
            theta = np.pi * (i / (2 * n_theta))
            node = mp.CreateNewNode(nid, float(np.cos(theta)), float(np.sin(theta)), float(z))
            node.AddDof(KM.TEMPERATURE)
            if i == 0 or i == 2 * n_theta:
                node.Fix(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)
            if j == 2 * n_z:
                top_sub.AddNode(node, 0)
            grid[(i, j)] = nid
            nid += 1

    # Kratos Quadrilateral3D9 node order:
    # 0=(0,0), 1=(2,0), 2=(2,2), 3=(0,2), 4=(1,0), 5=(2,1), 6=(1,2), 7=(0,1), 8=(1,1)
    eid = 1
    for j in range(n_z):
        for i in range(n_theta):
            i0, j0 = 2 * i, 2 * j
            conn = [
                grid[(i0, j0)], grid[(i0 + 2, j0)], grid[(i0 + 2, j0 + 2)], grid[(i0, j0 + 2)],
                grid[(i0 + 1, j0)], grid[(i0 + 2, j0 + 1)], grid[(i0 + 1, j0 + 2)], grid[(i0, j0 + 1)],
                grid[(i0 + 1, j0 + 1)],
            ]
            mp.CreateNewElement("SandboxElementQuad3D9N", eid, conn, props)
            eid += 1

    # Kratos Line3D3 node order: [end0, end1, mid]
    cid = 1
    j_top = 2 * n_z
    for i in range(n_theta):
        i0 = 2 * i
        cond = mp.CreateNewCondition(
            "SandboxConditionLine3D3N", cid,
            [grid[(i0 + 2, j_top)], grid[(i0, j_top)], grid[(i0 + 1, j_top)]],
            props,
        )
        top_sub.AddCondition(cond, 0)
        cid += 1

    form.register(mp, properties=props, boundary_sub_model_parts={1: top_sub})
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Solve()

    errs = [
        abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - nd.Y0 * (1.0 + nd.Z0 ** 2))
        for nd in mp.Nodes
    ]
    return float(max(errs)), mp


def main():
    ns = [4, 8, 16]
    hs = []
    errs = []
    last_mp = None
    for n in ns:
        max_err, mp = solve_cylinder_q9(n, n)
        hs.append(1.0 / n)
        errs.append(max_err)
        last_mp = mp
        print(f"Curved Q9 Cylinder {n:2d}x{n:2d} ({mp.NumberOfElements():3d} elems) | max |u - u_ex| = {max_err:.3e}")

    rates = [np.log(errs[i] / errs[i + 1]) / np.log(hs[i] / hs[i + 1]) for i in range(len(ns) - 1)]
    print(f"Observed nodal max-norm convergence rates: {[round(float(r), 2) for r in rates]}")

    # Render 3D curved surface colored by temperature + convergence plot
    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(11.5, 4.8), dpi=150)

    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    verts = []
    colors = []
    for elem in last_mp.Elements:
        geom = elem.GetGeometry()
        # Use the 4 corner vertices of each Q9 quad for crisp 3D surface rendering
        quad_pts = [(geom[k].X0, geom[k].Y0, geom[k].Z0) for k in range(4)]
        verts.append(quad_pts)
        colors.append(np.mean([geom[k].GetSolutionStepValue(KM.TEMPERATURE, 0) for k in range(9)]))

    cmap = plt.cm.plasma
    norm = plt.Normalize(min(colors), max(colors))
    poly = Poly3DCollection(verts, facecolors=cmap(norm(colors)), edgecolor="k", linewidth=0.25)
    ax1.add_collection3d(poly)
    ax1.set_xlim(-1.05, 1.05)
    ax1.set_ylim(-0.05, 1.05)
    ax1.set_zlim(0.0, 1.05)
    ax1.view_init(elev=24, azim=-55)
    ax1.set_xlabel("X")
    ax1.set_ylabel("Y")
    ax1.set_zlabel("Z")
    ax1.set_title("3D Curved Cylinder (`Quadrilateral3D9`)\nLaplace–Beltrami Solution $u(\\theta, z)$")
    mappable = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    mappable.set_array([])
    fig.colorbar(mappable, ax=ax1, shrink=0.72, pad=0.08, label="$u$")

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.loglog(hs, errs, "o-", color="#1f77b4", lw=2.2, ms=7, label="Curved `Quadrilateral3D9`")
    h_ref = np.array(hs)
    ax2.loglog(h_ref, errs[0] * (h_ref / h_ref[0]) ** 4, "k--", lw=1.3, label=r"$O(h^4)$ reference")
    ax2.loglog(h_ref, errs[0] * (h_ref / h_ref[0]) ** 3, "r:", lw=1.3, label=r"$O(h^3)$ reference")
    ax2.invert_xaxis()
    ax2.set_xlabel("Mesh size $h$")
    ax2.set_ylabel(r"Max nodal error $\|u_h - u_{\mathrm{exact}}\|_\infty$")
    ax2.set_title(f"Manifold Convergence (rates: {rates[0]:.2f}, {rates[1]:.2f})")
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend()

    fig.tight_layout()
    out_png = data_dir / "surface_laplace_beltrami_3d.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
