"""2D Incompressible Navier-Stokes Lid-Driven Cavity (Re = 100 and Re = 400).

Demonstrates:
- Equal-order mixed P1-P1 (VELOCITY, PRESSURE) space via basix.ufl.mixed_element
- SUPG + PSPG residual-based stabilization using ufl.CellDiameter(mesh) and |u|
- Reynolds-number continuation (Re = 1 -> 100 -> 400) with Kratos Newton-Raphson
- Quantitative comparison of centerline profiles against Ghia, Ghia & Shin (1982)
"""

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

# Reference Ghia, Ghia & Shin (1982), J. Comput. Phys. 48, 387-411
GHIA_Y = np.array([
    0.0000, 0.0547, 0.0625, 0.0703, 0.1016, 0.1719, 0.2813, 0.4531,
    0.5000, 0.6172, 0.7344, 0.8516, 0.9531, 0.9609, 0.9688, 0.9766, 1.0000,
])
GHIA_UX_RE100 = np.array([
    0.00000, -0.03717, -0.04192, -0.04775, -0.06434, -0.10150, -0.15662, -0.21090,
    -0.20581, -0.13641, 0.00332, 0.23151, 0.68717, 0.73722, 0.78871, 0.84123, 1.00000,
])
GHIA_UX_RE400 = np.array([
    0.00000, -0.08186, -0.09266, -0.10338, -0.14612, -0.24299, -0.32726, -0.17119,
    -0.11477, 0.02135, 0.16256, 0.29093, 0.55892, 0.61756, 0.68439, 0.75837, 1.00000,
])


def main():
    n_div = 32  # 32 x 32 -> 2048 P1 triangles
    mu_val = 1.0

    # 1. Mixed equal-order P1-P1 SUPG/PSPG Navier-Stokes weak form
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V_u = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    V_p = basix.ufl.element("Lagrange", "triangle", 1)
    W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
    up = ufl.Coefficient(W)
    vq = ufl.TestFunction(W)
    u, p = ufl.split(up)
    v, q = ufl.split(vq)

    rho_c = ufl.Constant(mesh)
    mu_c = ufl.Constant(mesh)
    h = ufl.CellDiameter(mesh)
    u_mag = ufl.sqrt(ufl.dot(u, u) + 1e-10)
    tau = 1.0 / ufl.sqrt((2.0 * rho_c * u_mag / h) ** 2 + (4.0 * mu_c / (h ** 2)) ** 2)

    conv = ufl.dot(ufl.grad(u), u)
    r_m = rho_c * conv + ufl.grad(p)
    eps_u = ufl.sym(ufl.grad(u))
    eps_v = ufl.sym(ufl.grad(v))

    F_ns = (
        rho_c * ufl.dot(conv, v)
        + 2.0 * mu_c * ufl.inner(eps_u, eps_v)
        - p * ufl.div(v)
        + q * ufl.div(u)
        + tau * ufl.dot(r_m, rho_c * ufl.dot(ufl.grad(v), u) + ufl.grad(q))
    ) * ufl.dx

    # 2. ModelPart setup
    model = KM.Model()
    mp = model.CreateModelPart("NavierStokesCavity")
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.GetProperties()[1]
    props.SetValue(KM.DENSITY, 1.0)
    props.SetValue(KM.DYNAMIC_VISCOSITY, mu_val)

    form = SandboxForm(
        F_ns,
        unknown=up,
        variables={up: (KM.VELOCITY, KM.PRESSURE)},
        constants={
            rho_c: ("Properties", KM.DENSITY),
            mu_c: ("Properties", KM.DYNAMIC_VISCOSITY),
        },
        metadata={"quadrature_degree": 3},
        name="navier_stokes_cavity_supg_pspg",
    )
    form.register(mp, properties=props, element_name="SandboxNavierStokes2D3N")
    create_unit_square_mesh(mp, n_div, n_div, "Triangle2D3", "SandboxNavierStokes2D3N", props)

    KM.VariableUtils().AddDof(KM.VELOCITY_X, mp)
    KM.VariableUtils().AddDof(KM.VELOCITY_Y, mp)
    KM.VariableUtils().AddDof(KM.PRESSURE, mp)

    eps = 1e-12
    for n in mp.Nodes:
        if abs(n.Y0 - 1.0) < eps and abs(n.X0) > eps and abs(n.X0 - 1.0) > eps:
            n.Fix(KM.VELOCITY_X)
            n.Fix(KM.VELOCITY_Y)
            n.SetSolutionStepValue(KM.VELOCITY_X, 1.0)
            n.SetSolutionStepValue(KM.VELOCITY_Y, 0.0)
        elif abs(n.X0) < eps or abs(n.X0 - 1.0) < eps or abs(n.Y0) < eps:
            n.Fix(KM.VELOCITY_X)
            n.Fix(KM.VELOCITY_Y)
        if abs(n.X0) < eps and abs(n.Y0) < eps:
            n.Fix(KM.PRESSURE)
            n.SetSolutionStepValue(KM.PRESSURE, 0.0)

    strategy = create_newton_raphson_strategy(
        mp, max_iterations=25, rel_tol=1e-8, abs_tol=1e-9
    )

    # 3. Reynolds-number continuation: Re = 10 -> 100 -> 250 -> 400
    cl_nodes = sorted([n for n in mp.Nodes if abs(n.X0 - 0.5) < 1e-6], key=lambda n: n.Y0)
    y_cl = np.array([n.Y0 for n in cl_nodes])
    profiles = {}

    for re in (10.0, 100.0, 250.0, 400.0):
        props.SetValue(KM.DENSITY, re)
        strategy.Solve()
        ux_cl = np.array([n.GetSolutionStepValue(KM.VELOCITY_X) for n in cl_nodes])
        profiles[int(re)] = ux_cl
        mid_ux = float(np.interp(0.5, y_cl, ux_cl))
        min_ux = float(np.min(ux_cl))
        print(f"Re = {re:5.1f} | u_x(0.5, 0.5) = {mid_ux:+.4f} | min u_x(0.5, y) = {min_ux:+.4f}")

    # 4. Save comparison figure vs Ghia et al. (1982)
    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6), dpi=150)

        ax1.plot(profiles[100], y_cl, "-", lw=2, label="Sandbox P1-P1 SUPG/PSPG (Re=100)")
        ax1.plot(GHIA_UX_RE100, GHIA_Y, "o", ms=5, label="Ghia et al. (1982) Re=100")
        ax1.plot(profiles[400], y_cl, "-", lw=2, label="Sandbox P1-P1 SUPG/PSPG (Re=400)")
        ax1.plot(GHIA_UX_RE400, GHIA_Y, "s", ms=5, label="Ghia et al. (1982) Re=400")
        ax1.set_xlabel(r"$u_x(0.5, y)$")
        ax1.set_ylabel(r"$y$")
        ax1.set_title("Vertical Centerline Velocity vs Ghia et al. (1982)")
        ax1.grid(True, alpha=0.3)
        ax1.legend(fontsize=8)

        # Velocity magnitude contour at Re = 400
        xs = np.array([n.X0 for n in mp.Nodes])
        ys = np.array([n.Y0 for n in mp.Nodes])
        ux = np.array([n.GetSolutionStepValue(KM.VELOCITY_X) for n in mp.Nodes])
        uy = np.array([n.GetSolutionStepValue(KM.VELOCITY_Y) for n in mp.Nodes])
        speed = np.hypot(ux, uy)
        tcf = ax2.tricontourf(xs, ys, speed, levels=24, cmap="viridis")
        fig.colorbar(tcf, ax=ax2, label="|u|")
        # Sparse quiver
        stride = max(1, len(xs) // 250)
        ax2.quiver(xs[::stride], ys[::stride], ux[::stride], uy[::stride], color="white", scale=12)
        ax2.set_aspect("equal")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_title("Lid-Driven Cavity Speed |u| at Re = 400")

        fig.tight_layout()
        out_png = data_dir / "cavity_re400_results.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
