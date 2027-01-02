"""Pure BSD-3-Clause SandboxApplication Example:
High-Péclet (Pe ~ 500) Skew Advection-Diffusion with Internal Discontinuity:
Galerkin vs SUPG vs SUPG + YZβ / Codina Crosswind DC vs Continuous Interior Penalty (CIP dS).

Requires ZERO FEniCSx packages (pure BSD-3-Clause) and generates
`data/skew_advection_stabilization.png`.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.stabilization import (
    advection_diffusion_residual,
    advection_diffusion_supg,
    cip_gradient_jump,
    codina_crosswind_dc,
    streamline_length,
    yzbeta_shock_capturing,
)


def solve_skew_advection(mode: str, n: int = 18, kappa_val: float = 1.0e-4):
    mesh = dsl.Mesh("Triangle2D3")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")

    kappa = dsl.Constant(mesh, name="kappa")
    ax = dsl.Constant(mesh, name="ax")
    ay = dsl.Constant(mesh, name="ay")
    a = dsl.as_vector([ax, ay])

    if mode == "galerkin":
        F = (kappa * dsl.inner(dsl.grad(u), dsl.grad(v)) + dsl.dot(a, dsl.grad(u)) * v) * dsl.dx
        link_dS = False
    elif mode == "supg":
        F = advection_diffusion_supg(u, v, a, kappa, 0.0, mesh, use_metric=True) * dsl.dx
        link_dS = False
    elif mode == "supg_dc":
        res = advection_diffusion_residual(u, a, kappa, 0.0)
        h_s = streamline_length(a, mesh)
        F = (
            advection_diffusion_supg(u, v, a, kappa, 0.0, mesh, use_metric=True)
            + yzbeta_shock_capturing(u, v, res, h_s, beta=1.0, c_yz=0.35)
            + codina_crosswind_dc(u, v, a, res, h_s, kappa=kappa, c_dc=0.6)
        ) * dsl.dx
        link_dS = False
    elif mode == "cip":
        F = (
            (kappa * dsl.inner(dsl.grad(u), dsl.grad(v)) + dsl.dot(a, dsl.grad(u)) * v) * dsl.dx
            + cip_gradient_jump(u, v, mesh, a=a, gamma=0.05) * dsl.dS
        )
        link_dS = True
    else:
        raise ValueError(mode)

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={
            kappa: ("Properties", KM.CONDUCTIVITY),
            ax: ("Properties", KM.VELOCITY_X),
            ay: ("Properties", KM.VELOCITY_Y),
        },
        name=f"skew_adv_{mode}",
    )

    model = KM.Model()
    mp = model.CreateModelPart(f"Skew_{mode}", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    theta = np.deg2rad(30.0)
    props[KM.CONDUCTIVITY] = kappa_val
    props[KM.VELOCITY_X] = float(np.cos(theta))
    props[KM.VELOCITY_Y] = float(np.sin(theta))

    create_unit_square_mesh(mp, n, n, "Triangle2D3", "SandboxElement2D3N", props)
    for node in mp.Nodes:
        node.AddDof(KM.TEMPERATURE)
        # Inflow boundaries: x=0 (u=1 for y>=0.25, else 0) and y=0 (u=0); outflow x=1 & y=1 natural
        if abs(node.X0) < 1e-12:
            node.Fix(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, 1.0 if node.Y0 >= 0.25 - 1e-12 else 0.0)
        elif abs(node.Y0) < 1e-12:
            node.Fix(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

    form.register(mp, properties=props, link_interior_facets=link_dS)
    max_it = 25 if mode == "supg_dc" else 5
    strat = create_newton_raphson_strategy(mp, max_iterations=max_it, rel_tol=1e-9, abs_tol=1e-9)
    strat.Solve()

    xs = np.array([nd.X0 for nd in mp.Nodes])
    ys = np.array([nd.Y0 for nd in mp.Nodes])
    us = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE, 0) for nd in mp.Nodes])
    id_to_idx = {nd.Id: i for i, nd in enumerate(mp.Nodes)}
    tris = np.array([[id_to_idx[nd.Id] for nd in elem.GetGeometry()] for elem in mp.Elements])
    return xs, ys, tris, us


def main():
    modes = [
        ("galerkin", "Unstabilized Galerkin"),
        ("supg", "SUPG (Metric Streamline)"),
        ("supg_dc", "SUPG + YZβ & Codina Crosswind DC"),
        ("cip", "Continuous Interior Penalty (CIP dS)"),
    ]

    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.6), dpi=150)

    for ax, (mode, title) in zip(axes.ravel(), modes):
        xs, ys, tris, us = solve_skew_advection(mode, n=18, kappa_val=1.0e-4)
        overshoot = max(0.0, float(np.max(us)) - 1.0)
        undershoot = max(0.0, -float(np.min(us)))
        print(f"{title:38s} | min(u)={np.min(us):+.4f}, max(u)={np.max(us):+.4f} "
              f"| overshoot={overshoot:.4f}, undershoot={undershoot:.4f}")

        triang = mtri.Triangulation(xs, ys, tris)
        levels = np.linspace(-0.2, 1.2, 29)
        cf = ax.tricontourf(triang, us, levels=levels, cmap="RdYlBu_r", extend="both")
        ax.set_title(f"{title}\nmin={np.min(us):.3f}, max={np.max(us):.3f}", fontsize=10.5)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        fig.colorbar(cf, ax=ax, shrink=0.85)

    fig.suptitle(r"High-Péclet Skew Advection ($\kappa=10^{-4}$, $\theta=30^\circ$, Pure-BSD DSL)", fontsize=12)
    fig.tight_layout()
    out_png = data_dir / "skew_advection_stabilization.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
