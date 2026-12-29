"""Quadratic P2-P2 (Triangle2D6) Stabilised Kovasznay Flow (Exact 2D Navier-Stokes Benchmark).

Demonstrates:
- High-order quadratic triangular elements (Triangle2D6) with equal-order mixed P2-P2 (VELOCITY, PRESSURE)
- SUPG + PSPG stabilization for steady nonlinear Navier-Stokes at Re = 40
- Quantitative L2 error verification against Kovasznay's (1948) exact analytical solution
"""

import math
from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox  # noqa: F401
import basix.ufl
import ufl

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy


def create_rect_tri6_mesh(mp, x0, x1, y0, y1, nx, ny, elem_name, props):
    """Create a structured Triangle2D6 mesh on [x0, x1] x [y0, y1]."""
    gx, gy = 2 * nx, 2 * ny
    nid = {}
    idx = 1
    for j in range(gy + 1):
        y = y0 + (y1 - y0) * j / gy
        for i in range(gx + 1):
            x = x0 + (x1 - x0) * i / gx
            mp.CreateNewNode(idx, x, y, 0.0)
            nid[(i, j)] = idx
            idx += 1

    eid = 1
    for j in range(ny):
        for i in range(nx):
            i0, j0 = 2 * i, 2 * j
            # Lower-right triangle: (i0,j0), (i0+2,j0), (i0+2,j0+2)
            # Kratos Triangle2D6: v0, v1, v2, mid(v0,v1), mid(v1,v2), mid(v2,v0)
            t1 = [
                nid[(i0, j0)],
                nid[(i0 + 2, j0)],
                nid[(i0 + 2, j0 + 2)],
                nid[(i0 + 1, j0)],
                nid[(i0 + 2, j0 + 1)],
                nid[(i0 + 1, j0 + 1)],
            ]
            # Upper-left triangle: (i0,j0), (i0+2,j0+2), (i0,j0+2)
            t2 = [
                nid[(i0, j0)],
                nid[(i0 + 2, j0 + 2)],
                nid[(i0, j0 + 2)],
                nid[(i0 + 1, j0 + 1)],
                nid[(i0 + 1, j0 + 2)],
                nid[(i0, j0 + 1)],
            ]
            mp.CreateNewElement(elem_name, eid, t1, props)
            eid += 1
            mp.CreateNewElement(elem_name, eid, t2, props)
            eid += 1


def kovasznay_exact(x: float, y: float, re: float):
    lam = 0.5 * re - math.sqrt(0.25 * re ** 2 + 4.0 * math.pi ** 2)
    ux = 1.0 - math.exp(lam * x) * math.cos(2.0 * math.pi * y)
    uy = (lam / (2.0 * math.pi)) * math.exp(lam * x) * math.sin(2.0 * math.pi * y)
    p = 0.5 * (1.0 - math.exp(2.0 * lam * x))
    return ux, uy, p


def solve_kovasznay(n_div: int, re: float = 40.0):
    x0, x1 = -0.5, 1.0
    y0, y1 = -0.5, 1.5
    nu_val = 1.0 / re

    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)))
    V_u = basix.ufl.element("Lagrange", "triangle", 2, shape=(2,))
    V_p = basix.ufl.element("Lagrange", "triangle", 2)
    W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V_u, V_p]))
    up = ufl.Coefficient(W)
    vq = ufl.TestFunction(W)
    u, p = ufl.split(up)
    v, q = ufl.split(vq)

    nu_c = ufl.Constant(mesh)
    h = ufl.sqrt(abs(ufl.JacobianDeterminant(mesh)))
    u_mag = ufl.sqrt(ufl.dot(u, u) + 1e-10)
    # P2-scaled stabilization parameter (c1 = 12 for quadratic elements)
    tau = 1.0 / ufl.sqrt((2.0 * u_mag / h) ** 2 + (12.0 * nu_c / (h ** 2)) ** 2)

    conv = ufl.dot(ufl.grad(u), u)
    # Full strong momentum residual including viscous Laplacian for P2 elements!
    r_m = conv + ufl.grad(p) - nu_c * ufl.div(ufl.grad(u))
    F_ns = (
        ufl.dot(conv, v)
        + nu_c * ufl.inner(ufl.grad(u), ufl.grad(v))
        - p * ufl.div(v)
        + q * ufl.div(u)
        + tau * ufl.dot(r_m, ufl.dot(ufl.grad(v), u) + ufl.grad(q))
    ) * ufl.dx

    model = KM.Model()
    mp = model.CreateModelPart(f"KovasznayP2_{n_div}")
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.GetProperties()[1]
    props.SetValue(KM.VISCOSITY, nu_val)

    form = SandboxForm(
        F_ns,
        unknown=up,
        variables={up: (KM.VELOCITY, KM.PRESSURE)},
        constants={nu_c: ("Properties", KM.VISCOSITY)},
        metadata={"quadrature_degree": 4},
        name="kovasznay_p2_p2_supg_pspg",
    )
    form.register(mp, properties=props, element_name="SandboxKovasznayP2")
    create_rect_tri6_mesh(mp, x0, x1, y0, y1, n_div, n_div, "SandboxKovasznayP2", props)

    KM.VariableUtils().AddDof(KM.VELOCITY_X, mp)
    KM.VariableUtils().AddDof(KM.VELOCITY_Y, mp)
    KM.VariableUtils().AddDof(KM.PRESSURE, mp)

    eps = 1e-12
    pinned = False
    for n in mp.Nodes:
        ux_e, uy_e, p_e = kovasznay_exact(n.X0, n.Y0, re)
        on_b = (
            abs(n.X0 - x0) < eps
            or abs(n.X0 - x1) < eps
            or abs(n.Y0 - y0) < eps
            or abs(n.Y0 - y1) < eps
        )
        if on_b:
            n.Fix(KM.VELOCITY_X)
            n.Fix(KM.VELOCITY_Y)
            n.SetSolutionStepValue(KM.VELOCITY_X, ux_e)
            n.SetSolutionStepValue(KM.VELOCITY_Y, uy_e)
        else:
            n.SetSolutionStepValue(KM.VELOCITY_X, 1.0)
        if not pinned and abs(n.X0 - x0) < eps and abs(n.Y0 - y0) < eps:
            n.Fix(KM.PRESSURE)
            n.SetSolutionStepValue(KM.PRESSURE, p_e)
            pinned = True

    strategy = create_newton_raphson_strategy(mp, max_iterations=15, abs_tol=1e-10)
    # 2-step Reynolds continuation (Re=10 -> target Re) for robust convergence on coarse meshes
    for re_step in (10.0, re):
        props.SetValue(KM.VISCOSITY, 1.0 / re_step)
        strategy.Solve()

    # Compute discrete nodal L2 relative errors
    u_err_sq = u_ex_sq = p_err_sq = p_ex_sq = 0.0
    for n in mp.Nodes:
        ux_e, uy_e, p_e = kovasznay_exact(n.X0, n.Y0, re)
        ux_h = n.GetSolutionStepValue(KM.VELOCITY_X)
        uy_h = n.GetSolutionStepValue(KM.VELOCITY_Y)
        p_h = n.GetSolutionStepValue(KM.PRESSURE)
        u_err_sq += (ux_h - ux_e) ** 2 + (uy_h - uy_e) ** 2
        u_ex_sq += ux_e ** 2 + uy_e ** 2
        p_err_sq += (p_h - p_e) ** 2
        p_ex_sq += p_e ** 2

    rel_u = math.sqrt(u_err_sq / u_ex_sq)
    rel_p = math.sqrt(p_err_sq / p_ex_sq)
    return mp, rel_u, rel_p


def main():
    re = 40.0
    results = []
    mp_fine = None
    for n_div in (6, 12):
        mp, err_u, err_p = solve_kovasznay(n_div, re=re)
        results.append((n_div, len(mp.Nodes), err_u, err_p))
        mp_fine = mp
        print(f"N={n_div:2d} ({len(mp.Nodes):4d} nodes) | rel L2(u) = {err_u:.4e} | rel L2(p) = {err_p:.4e}")

    ord_u = math.log(results[0][2] / results[1][2]) / math.log(2.0)
    ord_p = math.log(results[0][3] / results[1][3]) / math.log(2.0)
    print(f"Observed P2-P2 convergence rates: u order = {ord_u:.2f}, p order = {ord_p:.2f}")

    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xs = np.array([n.X0 for n in mp_fine.Nodes])
        ys = np.array([n.Y0 for n in mp_fine.Nodes])
        ux = np.array([n.GetSolutionStepValue(KM.VELOCITY_X) for n in mp_fine.Nodes])
        uy = np.array([n.GetSolutionStepValue(KM.VELOCITY_Y) for n in mp_fine.Nodes])
        p = np.array([n.GetSolutionStepValue(KM.PRESSURE) for n in mp_fine.Nodes])
        err = np.array([
            math.hypot(
                n.GetSolutionStepValue(KM.VELOCITY_X) - kovasznay_exact(n.X0, n.Y0, re)[0],
                n.GetSolutionStepValue(KM.VELOCITY_Y) - kovasznay_exact(n.X0, n.Y0, re)[1],
            )
            for n in mp_fine.Nodes
        ])

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6), dpi=150)
        c1 = ax1.tricontourf(xs, ys, np.hypot(ux, uy), levels=24, cmap="viridis")
        fig.colorbar(c1, ax=ax1, label="|u|")
        stride = max(1, len(xs) // 180)
        ax1.quiver(xs[::stride], ys[::stride], ux[::stride], uy[::stride], color="white", scale=18)
        ax1.set_aspect("equal")
        ax1.set_title("Kovasznay Flow Re = 40 (P2-P2 Triangle2D6)")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")

        c2 = ax2.tricontourf(xs, ys, err, levels=20, cmap="magma")
        fig.colorbar(c2, ax=ax2, label="|u_h - u_exact|")
        ax2.set_aspect("equal")
        ax2.set_title(f"Pointwise Velocity Error (rel L2 = {results[-1][2]:.2e})")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")

        fig.tight_layout()
        out_png = data_dir / "kovasznay_p2_results.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
