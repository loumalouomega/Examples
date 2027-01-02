"""Pure-BSD Demo: HPC AOT Read-Only Compute-Node Workflow & 3D Neo-Hookean GPU Runtime CSR.

Zero FEniCSx dependencies (uses SandboxApplication.dsl + aot_cli + gpu_runtime exclusively).
Run:
    python3 source/MainKratos.py
"""

from pathlib import Path
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.benchmark_runner import run_benchmarks
from KratosMultiphysics.SandboxApplication.compile_cache import export_aot_manifest, verify_aot_manifest
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_hpc_aot_readonly_workflow():
    """Login-node precompile -> manifest export -> relocate to 0500 read-only dir -> compiler-free AOT solve."""
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        login_cache = root / "login_cache"
        compute_cache = root / "compute_cache_ro"
        manifest_path = root / "aot_manifest.json"

        mesh = dsl.Mesh("Quadrilateral2D4")
        V = dsl.FunctionSpace(mesh, degree=1)
        u = dsl.Coefficient(V, name="u")
        v = dsl.TestFunction(V, name="v")
        f_src = dsl.Constant(mesh, name="f")
        F = dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx - f_src * v * dsl.dx

        # 1. Login node: compile once & export portable manifest
        form_login = SandboxForm(
            F, unknown=u, variables={u: KM.TEMPERATURE},
            constants={f_src: ("Properties", KM.HEAT_FLUX)},
            cache_dir=login_cache, name="hpc_aot_poisson",
        )
        form_login.compile()
        export_aot_manifest(login_cache, manifest_path)

        # 2. Ship cache to a different path and make it strictly read-only (0500)
        shutil.copytree(login_cache, compute_cache)
        verify = verify_aot_manifest(manifest_path, cache_dir=compute_cache)
        assert verify["ok"], f"AOT manifest verification failed: {verify}"

        try:
            for item in compute_cache.rglob("*"):
                os.chmod(item, stat.S_IRUSR | stat.S_IXUSR if item.is_dir() else stat.S_IRUSR)
            os.chmod(compute_cache, 0o500)

            # 3. Compute node: no compiler available, strict read-only AOT mode
            old_aot = os.environ.get("KRATOS_SANDBOX_AOT_ONLY")
            old_cc = os.environ.get("KRATOS_SANDBOX_CC")
            os.environ["KRATOS_SANDBOX_AOT_ONLY"] = "1"
            os.environ["KRATOS_SANDBOX_CC"] = "/nonexistent_hpc_compiler"
            try:
                form_compute = SandboxForm(
                    F, unknown=u, variables={u: KM.TEMPERATURE},
                    constants={f_src: ("Properties", KM.HEAT_FLUX)},
                    cache_dir=compute_cache, name="hpc_aot_poisson",
                )
                form_compute.compile()
                assert form_compute.compile_stats["cache_hit"] is True

                model = KM.Model()
                mp = model.CreateModelPart("ComputeNode", 2)
                mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = mp.CreateNewProperties(1)
                props[KM.HEAT_FLUX] = -4.0
                create_unit_square_mesh(mp, 4, 4, "Quadrilateral2D4", "SandboxElement2D4N", props)
                for nd in mp.Nodes:
                    nd.AddDof(KM.TEMPERATURE)
                    if nd.X0 < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or nd.Y0 < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
                        nd.Fix(KM.TEMPERATURE)
                        nd.SetSolutionStepValue(KM.TEMPERATURE, 0, nd.X0 ** 2 + nd.Y0 ** 2)
                form_compute.register(mp, properties=props)
                create_newton_raphson_strategy(mp, max_iterations=4, rel_tol=1e-12, abs_tol=1e-12).Solve()
                max_err = max(
                    abs(nd.GetSolutionStepValue(KM.TEMPERATURE, 0) - (nd.X0 ** 2 + nd.Y0 ** 2))
                    for nd in mp.Nodes
                )
            finally:
                if old_aot is None:
                    os.environ.pop("KRATOS_SANDBOX_AOT_ONLY", None)
                else:
                    os.environ["KRATOS_SANDBOX_AOT_ONLY"] = old_aot
                if old_cc is None:
                    os.environ.pop("KRATOS_SANDBOX_CC", None)
                else:
                    os.environ["KRATOS_SANDBOX_CC"] = old_cc
        finally:
            os.chmod(compute_cache, 0o700)
            for item in compute_cache.rglob("*"):
                os.chmod(item, 0o700 if item.is_dir() else 0o600)

        # Quick benchmark snapshot via benchmark_runner
        bench = run_benchmarks(nx=8, ny=8, repeats=3)
        return max_err, verify, bench


def run_3d_neohookean_cantilever_gpu_csr():
    """3D Large-Strain Total Lagrangian Neo-Hookean Hexahedra3D8 beam solved via live GPU runtime CSR."""
    mesh = dsl.Mesh("Hexahedra3D8")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(3,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    mu = E / (2.0 * (1.0 + nu))
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))

    I3 = dsl.Identity(3)
    F_def = I3 + dsl.grad(u)
    J = dsl.det(F_def)
    # First Piola-Kirchhoff stress P = mu*(F - F^{-T}) + lam*ln(J)*F^{-T}
    FinvT = dsl.transpose(dsl.inv(F_def))
    P = mu * (F_def - FinvT) + lam * dsl.ln(J) * FinvT
    body = dsl.as_vector([0.0, 0.0, -3.5])
    F_res = dsl.inner(P, dsl.grad(v)) * dsl.dx - dsl.inner(body, v) * dsl.dx

    form = SandboxForm(
        F_res,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={E: ("Properties", KM.YOUNG_MODULUS), nu: ("Properties", KM.POISSON_RATIO)},
        metadata={"quadrature_degree": 2},
        name="demo_3d_neohookean_gpu_hex8",
    )

    def _make_beam(name: str):
        model = KM.Model()
        mp = model.CreateModelPart(name, 2)
        mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        props = mp.CreateNewProperties(1)
        props[KM.YOUNG_MODULUS] = 2.5e3
        props[KM.POISSON_RATIO] = 0.30

        nx, ny, nz = 5, 2, 2
        Lx, Ly, Lz = 3.0, 0.6, 0.6
        grid = {}
        nid = 1
        for k in range(nz + 1):
            for j in range(ny + 1):
                for i in range(nx + 1):
                    nd = mp.CreateNewNode(nid, Lx * i / nx, Ly * j / ny, Lz * k / nz)
                    nd.AddDof(KM.DISPLACEMENT_X)
                    nd.AddDof(KM.DISPLACEMENT_Y)
                    nd.AddDof(KM.DISPLACEMENT_Z)
                    if i == 0:
                        nd.Fix(KM.DISPLACEMENT_X)
                        nd.Fix(KM.DISPLACEMENT_Y)
                        nd.Fix(KM.DISPLACEMENT_Z)
                    grid[(i, j, k)] = nid
                    nid += 1
        eid = 1
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    conn = [
                        grid[(i, j, k)], grid[(i + 1, j, k)], grid[(i + 1, j + 1, k)], grid[(i, j + 1, k)],
                        grid[(i, j, k + 1)], grid[(i + 1, j, k + 1)], grid[(i + 1, j + 1, k + 1)], grid[(i, j + 1, k + 1)],
                    ]
                    mp.CreateNewElement("SandboxElement3D8N", eid, conn, props)
                    eid += 1
        form.register(mp, properties=props)
        return model, mp

    _, mp_cpu = _make_beam("NH_CPU")
    create_newton_raphson_strategy(mp_cpu, max_iterations=15, rel_tol=1e-11, abs_tol=1e-11).Solve()

    _, mp_gpu = _make_beam("NH_GPU")
    rt = form.compile_gpu_runtime(backend="kokkos")
    res = rt.solve_newton(mp_gpu, max_iterations=15, tol=1e-11)
    assert res["converged"], f"3D Neo-Hookean GPU Newton did not converge: {res['residual_history']}"

    max_err = 0.0
    for nc, ng in zip(mp_cpu.Nodes, mp_gpu.Nodes):
        for var in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
            max_err = max(max_err, abs(nc.GetSolutionStepValue(var, 0) - ng.GetSolutionStepValue(var, 0)))

    tip_uz = min(nd.GetSolutionStepValue(KM.DISPLACEMENT_Z, 0) for nd in mp_gpu.Nodes)
    return mp_gpu, res["residual_history"], max_err, tip_uz, res["assembled"]["nnz"]


def main():
    print("=" * 74)
    print("Pure-BSD HPC Read-Only AOT Workflow & 3D Neo-Hookean Live GPU Runtime CSR")
    print("=" * 74)

    aot_err, aot_ver, bench = run_hpc_aot_readonly_workflow()
    print(f"  HPC AOT Read-Only (0500, no compiler) | verified={aot_ver['verified_kernels']} kernel(s) | solve err = {aot_err:.3e}")
    assert aot_err < 1e-12
    for row in bench.get("benchmarks", []):
        print(f"    Benchmark [{row['name']}]: {row}")

    mp_gpu, hist, nh_err, tip_uz, nnz = run_3d_neohookean_cantilever_gpu_csr()
    print(
        f"  3D Neo-Hookean Hex8 Live Kokkos CSR (nnz={nnz}) | iters={len(hist)} | "
        f"tip u_z={tip_uz:.4f} | max err vs CPU = {nh_err:.3e}"
    )
    assert nh_err < 1e-10

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(12.4, 5.0))
        ax1 = fig.add_subplot(121, projection="3d")
        x0 = np.array([nd.X0 for nd in mp_gpu.Nodes])
        y0 = np.array([nd.Y0 for nd in mp_gpu.Nodes])
        z0 = np.array([nd.Z0 for nd in mp_gpu.Nodes])
        xd = np.array([nd.X0 + nd.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for nd in mp_gpu.Nodes])
        yd = np.array([nd.Y0 + nd.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for nd in mp_gpu.Nodes])
        zd = np.array([nd.Z0 + nd.GetSolutionStepValue(KM.DISPLACEMENT_Z, 0) for nd in mp_gpu.Nodes])
        umag = np.sqrt((xd - x0) ** 2 + (yd - y0) ** 2 + (zd - z0) ** 2)

        ax1.scatter(x0, y0, z0, c="lightgray", s=16, alpha=0.5, label="Undeformed")
        sc = ax1.scatter(xd, yd, zd, c=umag, cmap="turbo", s=36, label="Deformed (1x)")
        fig.colorbar(sc, ax=ax1, shrink=0.68, label="|u|")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_zlabel("z")
        ax1.set_title(f"3D Neo-Hookean Beam via Live Kokkos CSR (err={nh_err:.1e})")
        ax1.legend(loc="upper left", fontsize=8)

        ax2 = fig.add_subplot(122)
        ax2.semilogy(range(len(hist)), [max(r, 1e-16) for r in hist], "o-", lw=2.2, ms=7, color="#2ca02c", label="3D Neo-Hookean GPU CSR Newton")
        ax2.set_xlabel("Newton Iteration")
        ax2.set_ylabel("Global Free Residual ||r||_2")
        ax2.set_title(f"Quadratic Newton Convergence (AOT 0500 err={aot_err:.1e})")
        ax2.grid(True, which="both", alpha=0.35)
        ax2.legend(loc="upper right")

        fig.tight_layout()
        out_png = OUT_DIR / "hpc_aot_and_3d_hyperelastic_gpu.png"
        fig.savefig(out_png, dpi=150)
        plt.close(fig)
        print(f"Saved plot: {out_png}")
    except Exception as exc:
        print(f"Skipping plot: {exc}")


if __name__ == "__main__":
    main()
