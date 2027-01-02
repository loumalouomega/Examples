"""Pure-BSD Demo: Live GPU / Kokkos / SYCL / OpenMP-Target Runtime Batch Assembly & CSR Scatter.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + gpu_runtime.py exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_cube_mesh,
    create_unit_square_mesh,
)

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_2d_elasticity_gpu_runtime():
    """Compile and execute Kokkos, SYCL, and OpenMP-Target runtime CSR assemblers on 2D Q4 elasticity."""
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    F = dsl.inner(sigma, eps_v) * dsl.dx

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
        name="demo_gpu_elast_q4",
    )

    def _make_mp(name: str):
        model = KM.Model()
        mp = model.CreateModelPart(name, 2)
        mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        props = mp.CreateNewProperties(1)
        props[KM.YOUNG_MODULUS] = 2.0e4
        props[KM.POISSON_RATIO] = 0.30
        create_unit_square_mesh(mp, 8, 8, "Quadrilateral2D4", "SandboxElement2D4N", props)
        for nd in mp.Nodes:
            nd.AddDof(KM.DISPLACEMENT_X)
            nd.AddDof(KM.DISPLACEMENT_Y)
            if nd.X0 < 1e-12:
                nd.Fix(KM.DISPLACEMENT_X)
                nd.Fix(KM.DISPLACEMENT_Y)
            elif abs(nd.X0 - 1.0) < 1e-12:
                nd.Fix(KM.DISPLACEMENT_X)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.08)
                nd.Fix(KM.DISPLACEMENT_Y)
                nd.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.04)
        form.register(mp, properties=props)
        return model, mp

    _, mp_cpu = _make_mp("ElastCPU")
    create_newton_raphson_strategy(mp_cpu, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12).Solve()

    backend_stats = {}
    mp_gpu_last = None
    for backend in ("kokkos", "sycl", "openmp_target"):
        _, mp_gpu = _make_mp(f"ElastGPU_{backend}")
        rt = form.compile_gpu_runtime(backend=backend)
        res = rt.solve_newton(mp_gpu, max_iterations=5, tol=1e-12)
        assert res["converged"]
        max_err = max(
            max(
                abs(nc.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) - ng.GetSolutionStepValue(KM.DISPLACEMENT_X, 0)),
                abs(nc.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) - ng.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)),
            )
            for nc, ng in zip(mp_cpu.Nodes, mp_gpu.Nodes)
        )
        assert max_err < 1e-11
        backend_stats[backend] = {
            "max_err": max_err,
            "assemble_ms": res["assembled"]["assemble_time_s"] * 1e3,
            "nnz": res["assembled"]["nnz"],
            "omp_threads": rt.omp_threads,
            "device_enabled": rt.device_enabled,
        }
        mp_gpu_last = mp_gpu

    return mp_gpu_last, backend_stats


def run_3d_nonlinear_gpu_runtime():
    """3D nonlinear diffusion `(1 + u^2) grad(u)·grad(v)` on Tetrahedra3D4 via GPU runtime Newton."""
    mesh = dsl.Mesh("Tetrahedra3D4")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    f_src = dsl.Constant(mesh, name="f")
    F = (1.0 + u * u) * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - f_src * v * dsl.dx

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={f_src: ("Properties", KM.HEAT_FLUX)},
        name="demo_gpu_nl_tet4",
    )

    def _make_3d(name: str):
        model = KM.Model()
        mp = model.CreateModelPart(name, 2)
        mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        props = mp.CreateNewProperties(1)
        props[KM.HEAT_FLUX] = 6.0
        create_unit_cube_mesh(mp, 4, 4, 4, "Tetrahedra3D4", "SandboxElement3D4N", props)
        for nd in mp.Nodes:
            nd.AddDof(KM.TEMPERATURE)
            on_bnd = (
                nd.X0 < 1e-12 or abs(nd.X0 - 1.0) < 1e-12
                or nd.Y0 < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12
                or nd.Z0 < 1e-12 or abs(nd.Z0 - 1.0) < 1e-12
            )
            if on_bnd:
                nd.Fix(KM.TEMPERATURE)
                nd.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.25 * nd.X0 + 0.1 * nd.Y0)
        form.register(mp, properties=props)
        return model, mp

    _, mp_cpu = _make_3d("NL3D_CPU")
    create_newton_raphson_strategy(mp_cpu, max_iterations=12, rel_tol=1e-12, abs_tol=1e-12).Solve()

    _, mp_gpu = _make_3d("NL3D_GPU")
    rt = form.compile_gpu_runtime(backend="openmp_target")
    res = rt.solve_newton(mp_gpu, max_iterations=12, tol=1e-12)
    assert res["converged"]
    max_err = max(
        abs(nc.GetSolutionStepValue(KM.TEMPERATURE, 0) - ng.GetSolutionStepValue(KM.TEMPERATURE, 0))
        for nc, ng in zip(mp_cpu.Nodes, mp_gpu.Nodes)
    )
    assert max_err < 1e-11
    return max_err, res["residual_history"], mp_gpu.NumberOfElements(), res["assembled"]["nnz"]


def main():
    print("=" * 72)
    print("Pure-BSD Live GPU / Kokkos / SYCL / OpenMP-Target Runtime CSR Assembly")
    print("=" * 72)

    mp_elast, bstats = run_2d_elasticity_gpu_runtime()
    for b, st in bstats.items():
        print(
            f"  2D Q4 Elasticity [{b:13s}] | nnz={st['nnz']:4d} | CSR asm={st['assemble_ms']:.3f} ms "
            f"| threads={st['omp_threads']} | max err vs CPU = {st['max_err']:.3e}"
        )

    nl_err, hist, ne_3d, nnz_3d = run_3d_nonlinear_gpu_runtime()
    print(
        f"  3D Tet4 Nonlinear (ne={ne_3d}, nnz={nnz_3d}) | Newton iters={len(hist)} "
        f"| final res={hist[-1]:.2e} | max err vs CPU = {nl_err:.3e}"
    )

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))

        # Left: Deformed 2D Q4 elasticity mesh colored by |u|
        xs = np.array([nd.X0 + 2.5 * nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for nd in mp_elast.Nodes])
        ys = np.array([nd.Y0 + 2.5 * nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for nd in mp_elast.Nodes])
        umag = np.array([
            np.hypot(nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0), nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0))
            for nd in mp_elast.Nodes
        ])
        sc = ax1.tricontourf(xs, ys, umag, levels=20, cmap="turbo")
        plt.colorbar(sc, ax=ax1, label="|u|")
        ax1.set_aspect("equal")
        ax1.set_xlabel("x (2.5x deformed)")
        ax1.set_ylabel("y (2.5x deformed)")
        ax1.set_title(f"Live Kokkos/SYCL/OMP CSR Elasticity (vs CPU {bstats['kokkos']['max_err']:.1e})")

        # Right: 3D nonlinear Tet4 quadratic Newton convergence history
        iters = list(range(len(hist)))
        ax2.semilogy(iters, [max(r, 1e-16) for r in hist], "s-", lw=2.2, ms=7, color="#d62728", label="3D Tet4 Nonlinear Diffusion")
        ax2.set_xlabel("Newton Iteration")
        ax2.set_ylabel("Global Free Residual ||r||_2")
        ax2.set_title(f"3D GPU-Runtime CSR Newton (ne={ne_3d}, err vs CPU {nl_err:.1e})")
        ax2.grid(True, which="both", alpha=0.35)
        ax2.legend(loc="upper right")

        fig.tight_layout()
        out_png = OUT_DIR / "gpu_runtime_csr.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
