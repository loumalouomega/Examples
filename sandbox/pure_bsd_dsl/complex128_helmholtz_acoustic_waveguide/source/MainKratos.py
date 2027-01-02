"""Pure BSD-3-Clause SandboxApplication Example:
Complex-Valued (complex128) 2D Helmholtz Acoustic Waveguide with Sommerfeld Absorbing Robin BC.

Solves `-Delta p - k^2 p = 0` on [0, 2] x [0, 0.5] using quadratic Triangle2D6 elements:
  - Left wall x = 0:  incident plane-wave source p(0, y) = 1 + 0j
  - Right wall x = 2: first-order Sommerfeld absorbing BC dp/dn - i*k*p = 0 (ds(1))
  - Top/bottom walls: sound-hard Neumann dp/dn = 0

Exact traveling wave: p(x, y) = exp(i * k * x) = cos(k*x) + i*sin(k*x) (zero reflection).
Requires ZERO FEniCSx packages (pure BSD-3-Clause) and generates `data/helmholtz_complex128.png`.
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


def solve_waveguide(k_val: float, nx: int = 16, ny: int = 4, Lx: float = 2.0, Ly: float = 0.5):
    mesh = dsl.Mesh("Triangle2D6")
    V = dsl.FunctionSpace(mesh, degree=2)
    p = dsl.Coefficient(V, name="p")
    v = dsl.TestFunction(V, name="v")

    k2 = dsl.Constant(mesh, name="k2")
    ik = dsl.Constant(mesh, name="ik")

    # Weak form: int(grad(p).grad(v) - k^2 p v) dx - i*k int_{x=Lx} p v ds(1) = 0
    F = (
        (dsl.inner(dsl.grad(p), dsl.grad(v)) - k2 * dsl.inner(p, v)) * dsl.dx
        + (-ik * dsl.inner(p, v)) * dsl.ds(1)
    )

    model = KM.Model()
    mp = model.CreateModelPart("ComplexHelmholtz", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)  # Re(p)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)     # Im(p)
    props = mp.CreateNewProperties(1)

    create_unit_square_mesh(mp, nx, ny, "Triangle2D6", "SandboxElement2D6N", props)
    # Stretch unit square [0, 1]^2 -> waveguide [0, Lx] x [0, Ly]
    for node in mp.Nodes:
        node.X0 *= Lx
        node.X = node.X0
        node.Y0 *= Ly
        node.Y = node.Y0
        node.AddDof(KM.TEMPERATURE)
        node.AddDof(KM.PRESSURE)

    # Tag right absorbing outlet x = Lx as ds(1)
    right_mp = mp.CreateSubModelPart("SommerfeldOutlet")
    cid = 1
    for elem in mp.Elements:
        geom = elem.GetGeometry()
        for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
            if abs(geom[a].X0 - Lx) < 1e-12 and abs(geom[b].X0 - Lx) < 1e-12:
                cnids = [geom[a].Id, geom[b].Id, geom[mid].Id]
                right_mp.AddNodes(cnids)
                right_mp.CreateNewCondition("SandboxCondition2D3N", cid, cnids, props)
                cid += 1

    form = SandboxForm(
        F,
        unknown=p,
        variables={p: (KM.TEMPERATURE, KM.PRESSURE)},
        constants={k2: complex(k_val ** 2, 0.0), ik: complex(0.0, k_val)},
        scalar_type="complex128",
        metadata={"quadrature_degree": 4},
        name=f"complex128_waveguide_k{k_val:.3f}",
    )
    form.register(mp, properties=props, boundary_sub_model_parts={1: right_mp})

    # Incident wave Dirichlet BC on left inlet x = 0: p = 1 + 0j
    for node in mp.Nodes:
        if abs(node.X0) < 1e-12:
            node.Fix(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, 1.0)
            node.Fix(KM.PRESSURE)
            node.SetSolutionStepValue(KM.PRESSURE, 0, 0.0)

    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-11, abs_tol=1e-12)
    strat.Solve()

    xs = np.array([nd.X0 for nd in mp.Nodes])
    ys = np.array([nd.Y0 for nd in mp.Nodes])
    p_re = np.array([nd.GetSolutionStepValue(KM.TEMPERATURE, 0) for nd in mp.Nodes])
    p_im = np.array([nd.GetSolutionStepValue(KM.PRESSURE, 0) for nd in mp.Nodes])
    p_num = p_re + 1j * p_im
    p_ex = np.exp(1j * k_val * xs)
    rel_l2 = float(np.linalg.norm(p_num - p_ex) / np.linalg.norm(p_ex))
    max_amp_err = float(np.max(np.abs(np.abs(p_num) - 1.0)))
    return xs, ys, p_re, p_im, rel_l2, max_amp_err


def main():
    ks = [np.pi, 2.0 * np.pi, 3.0 * np.pi]
    saved_case = None
    for k_val in ks:
        xs, ys, p_re, p_im, rel_l2, max_amp_err = solve_waveguide(k_val, nx=18, ny=4)
        print(f"k = {k_val/np.pi:.1f}*pi | rel_L2_err = {rel_l2:.3e} | max||p|-1| = {max_amp_err:.3e}")
        if abs(k_val - 2.0 * np.pi) < 1e-9:
            saved_case = (k_val, xs, ys, p_re, p_im, rel_l2)

    k_val, xs, ys, p_re, p_im, rel_l2 = saved_case
    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(9.5, 7.6), dpi=150)

    triang = mtri.Triangulation(xs, ys)
    cf1 = ax1.tricontourf(triang, p_re, levels=25, cmap="RdBu_r")
    ax1.set_aspect("equal")
    ax1.set_title(r"2D Acoustic Waveguide ($k = 2\pi$, Pure-BSD `complex128` P2): $\mathrm{Re}(p)$")
    ax1.set_ylabel("y")
    fig.colorbar(cf1, ax=ax1)

    cf2 = ax2.tricontourf(triang, p_im, levels=25, cmap="RdBu_r")
    ax2.set_aspect("equal")
    ax2.set_title(r"$\mathrm{Im}(p)$ (Sommerfeld ABC on $x = 2$: zero reflection)")
    ax2.set_ylabel("y")
    fig.colorbar(cf2, ax=ax2)

    # Centerline slice y = 0.25 vs exact exp(i*k*x)
    mask = np.abs(ys - 0.25) < 1e-9
    order = np.argsort(xs[mask])
    x_line = xs[mask][order]
    re_line = p_re[mask][order]
    im_line = p_im[mask][order]
    x_dense = np.linspace(0.0, 2.0, 300)

    ax3.plot(x_dense, np.cos(k_val * x_dense), "-", color="#1f77b4", lw=1.8, label=r"Exact $\cos(kx)$")
    ax3.plot(x_line, re_line, "o", color="#1f77b4", ms=4.0, label=r"Sandbox $\mathrm{Re}(p)$")
    ax3.plot(x_dense, np.sin(k_val * x_dense), "--", color="#d62728", lw=1.8, label=r"Exact $\sin(kx)$")
    ax3.plot(x_line, im_line, "s", color="#d62728", ms=3.5, label=r"Sandbox $\mathrm{Im}(p)$")
    ax3.plot(x_line, np.hypot(re_line, im_line), "k:", lw=1.6, label=r"Envelope $|p| \equiv 1$")
    ax3.set_xlabel("x")
    ax3.set_ylabel("Acoustic Pressure")
    ax3.set_title(f"Centerline Profile ($y = 0.25$) — Relative $L^2$ Error = {rel_l2:.2e}")
    ax3.grid(True, alpha=0.3)
    ax3.legend(ncol=3, fontsize=8.5)

    fig.tight_layout()
    out_png = data_dir / "helmholtz_complex128.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
