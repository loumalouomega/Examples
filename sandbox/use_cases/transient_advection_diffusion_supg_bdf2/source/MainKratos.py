"""Transient Rotating-Pulse Advection-Diffusion with SUPG Stabilization and BDF2 Time Integration.

Demonstrates:
- High-Peclet advection-diffusion with SUPG stabilization (ufl.CellDiameter)
- Spatially varying swirling velocity field b(x, y) bound as a nodal VELOCITY UFL Coefficient
- Second-order BDF2 time integration using Kratos buffer steps (TEMPERATURE, 1) and (TEMPERATURE, 2)
- DELTA_TIME read dynamically from ProcessInfo
"""

import math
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


def initial_pulse(x: float, y: float) -> float:
    return math.exp(-((x - 0.5) ** 2 + (y - 0.25) ** 2) / (2.0 * 0.06 ** 2))


def main():
    n_div = 30
    kappa_val = 1.0e-4  # high Peclet number (~1e4)
    n_steps = 40
    t_end = 2.0  # one full revolution for omega = pi
    dt = t_end / n_steps

    # 1. Define BDF2 + SUPG advection-diffusion form
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    Vs = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
    Vv = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))

    u = ufl.Coefficient(Vs)
    u_n = ufl.Coefficient(Vs)
    u_nm1 = ufl.Coefficient(Vs)
    b_vel = ufl.Coefficient(Vv)
    v = ufl.TestFunction(Vs)

    dt_c = ufl.Constant(mesh)
    k_c = ufl.Constant(mesh)

    # Strong residual for P1 elements (Laplacian vanishes inside element)
    du_dt = (1.5 * u - 2.0 * u_n + 0.5 * u_nm1) / dt_c
    r_strong = du_dt + ufl.dot(b_vel, ufl.grad(u))

    h = ufl.CellDiameter(mesh)
    b_mag = ufl.sqrt(ufl.dot(b_vel, b_vel) + 1e-12)
    tau_supg = 1.0 / ufl.sqrt((2.0 / dt_c) ** 2 + (2.0 * b_mag / h) ** 2 + (4.0 * k_c / (h ** 2)) ** 2)

    F_bdf2 = (
        du_dt * v
        + ufl.dot(b_vel, ufl.grad(u)) * v
        + k_c * ufl.inner(ufl.grad(u), ufl.grad(v))
        + tau_supg * r_strong * ufl.dot(b_vel, ufl.grad(v))
    ) * ufl.dx

    # 2. Build Kratos ModelPart with buffer_size = 3
    model = KM.Model()
    mp = model.CreateModelPart("RotatingPulse")
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    props = mp.GetProperties()[1]
    props.SetValue(KM.CONDUCTIVITY, kappa_val)

    form = SandboxForm(
        F_bdf2,
        unknown=u,
        variables={
            u: KM.TEMPERATURE,
            u_n: (KM.TEMPERATURE, 1),
            u_nm1: (KM.TEMPERATURE, 2),
            b_vel: KM.VELOCITY,
        },
        constants={
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
            k_c: ("Properties", KM.CONDUCTIVITY),
        },
        metadata={"quadrature_degree": 3},
        name="advection_diffusion_supg_bdf2",
    )
    form.register(mp, properties=props, element_name="SandboxAdvDiff2D3N")
    create_unit_square_mesh(mp, n_div, n_div, "Triangle2D3", "SandboxAdvDiff2D3N", props)
    mp.SetBufferSize(3)
    mp.ProcessInfo[KM.DELTA_TIME] = dt

    KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)

    # Set swirling rigid-body rotation velocity and initial Gaussian pulse
    for n in mp.Nodes:
        vx = -math.pi * (n.Y0 - 0.5)
        vy = math.pi * (n.X0 - 0.5)
        u0 = initial_pulse(n.X0, n.Y0)
        for s in range(3):
            n.SetSolutionStepValue(KM.VELOCITY, s, KM.Array3([vx, vy, 0.0]))
            n.SetSolutionStepValue(KM.TEMPERATURE, s, u0)
        if abs(n.X0) < 1e-12 or abs(n.X0 - 1.0) < 1e-12 or abs(n.Y0) < 1e-12 or abs(n.Y0 - 1.0) < 1e-12:
            n.Fix(KM.TEMPERATURE)
            n.SetSolutionStepValue(KM.TEMPERATURE, 0, 0.0)

    strategy = create_newton_raphson_strategy(mp, max_iterations=5, abs_tol=1e-11)

    # 3. Time loop (save snapshots at t = 0, T/4, T/2, T)
    snapshots = {0: np.array([n.GetSolutionStepValue(KM.TEMPERATURE, 0) for n in mp.Nodes])}
    snap_steps = {n_steps // 4, n_steps // 2, n_steps}

    for step in range(1, n_steps + 1):
        t = step * dt
        mp.CloneTimeStep(t)
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        strategy.Solve()
        vals = np.array([n.GetSolutionStepValue(KM.TEMPERATURE, 0) for n in mp.Nodes])
        if step in snap_steps:
            snapshots[step] = vals.copy()
            print(f"Step {step:2d} (t={t:.2f}s) | T_min = {vals.min():+.4f} | T_max = {vals.max():.4f}")

    # 4. Plot 4 snapshots over one full rotation
    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xs = np.array([n.X0 for n in mp.Nodes])
        ys = np.array([n.Y0 for n in mp.Nodes])
        fig, axes = plt.subplots(1, 4, figsize=(14, 3.3), dpi=150)
        for ax, st in zip(axes, sorted(snapshots.keys())):
            tcf = ax.tricontourf(xs, ys, snapshots[st], levels=np.linspace(-0.05, 1.05, 23), cmap="coolwarm")
            ax.set_aspect("equal")
            ax.set_title(f"t = {st * dt:.2f} s")
            ax.set_xlabel("x")
            if st == 0:
                ax.set_ylabel("y")
        fig.colorbar(tcf, ax=axes.ravel().tolist(), shrink=0.85, label="Temperature")
        fig.suptitle("SUPG + BDF2 Rotating Gaussian Pulse (Pe ~ 10⁴)", y=1.02)
        out_png = data_dir / "rotating_pulse_bdf2_supg.png"
        fig.savefig(out_png, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
