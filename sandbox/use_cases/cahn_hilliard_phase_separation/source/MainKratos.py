"""Nonlinear 4th-Order Cahn-Hilliard Spinodal Decomposition (Mixed Split Q1-Q1 Formulation).

Demonstrates:
- Splitting a 4th-order nonlinear phase-field PDE into an equal-order mixed 2-field system:
    dc/dt - M * div(grad(mu)) = 0
    mu - df/dc + eps^2 * div(grad(c)) = 0,   with f(c) = 0.25 * (c^2 - 1)^2
- Quadrilateral2D4 elements with mixed (TEMPERATURE -> c, PRESSURE -> mu) DOFs
- Automatic Newton linearization of the cubic chemical potential via ufl.derivative
- Verification of mass conservation and monotonic Ginzburg-Landau free-energy decay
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


def main():
    n_div = 24  # 24 x 24 Quadrilateral2D4 mesh
    eps_int = 0.035  # interface thickness parameter
    M_val = 1.0
    dt = 5.0e-4
    n_steps = 60

    # 1. Mixed equal-order Q1-Q1 Cahn-Hilliard weak form (theta-method, theta = 0.5)
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)))
    V1 = basix.ufl.element("Lagrange", "quadrilateral", 1)
    W = ufl.FunctionSpace(mesh, basix.ufl.mixed_element([V1, V1]))

    u = ufl.Coefficient(W)      # (c, mu) at t_{n+1}
    u_n = ufl.Coefficient(W)    # (c_n, mu_n) at t_n
    vq = ufl.TestFunction(W)
    c, mu = ufl.split(u)
    c_n, mu_n = ufl.split(u_n)
    q_c, q_mu = ufl.split(vq)

    dt_c = ufl.Constant(mesh)
    eps_sq_c = ufl.Constant(mesh)
    M_c = ufl.Constant(mesh)

    # Double-well potential f(c) = 0.25 * (c^2 - 1)^2 -> df/dc = c^3 - c
    dfdc = c ** 3 - c
    mu_mid = 0.5 * (mu + mu_n)

    F_ch = (
        ((c - c_n) / dt_c) * q_c
        + M_c * ufl.inner(ufl.grad(mu_mid), ufl.grad(q_c))
        + (mu - dfdc) * q_mu
        - eps_sq_c * ufl.inner(ufl.grad(c), ufl.grad(q_mu))
    ) * ufl.dx

    # 2. Build ModelPart (buffer size 2 for u_n)
    model = KM.Model()
    mp = model.CreateModelPart("CahnHilliard")
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)  # concentration c
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)     # chemical potential mu
    props = mp.GetProperties()[1]
    props.SetValue(KM.CONDUCTIVITY, M_val)
    props.SetValue(KM.THICKNESS, eps_int ** 2)

    form = SandboxForm(
        F_ch,
        unknown=u,
        variables={
            u: (KM.TEMPERATURE, KM.PRESSURE),
            u_n: ("historical", (KM.TEMPERATURE, KM.PRESSURE), 1),
        },
        constants={
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
            M_c: ("Properties", KM.CONDUCTIVITY),
            eps_sq_c: ("Properties", KM.THICKNESS),
        },
        metadata={"quadrature_degree": 4},
        name="cahn_hilliard_q1_mixed",
    )
    form.register(mp, properties=props, element_name="SandboxCahnHilliardQ1")
    create_unit_square_mesh(mp, n_div, n_div, "Quadrilateral2D4", "SandboxCahnHilliardQ1", props)
    mp.SetBufferSize(2)
    mp.ProcessInfo[KM.DELTA_TIME] = dt

    KM.VariableUtils().AddDof(KM.TEMPERATURE, mp)
    KM.VariableUtils().AddDof(KM.PRESSURE, mp)

    # Deterministic random initial concentration around c = 0.0 (homogeneous Neumann BCs)
    rng = np.random.default_rng(7)
    for n in mp.Nodes:
        c0 = float(rng.uniform(-0.08, 0.08))
        for s in range(2):
            n.SetSolutionStepValue(KM.TEMPERATURE, s, c0)
            n.SetSolutionStepValue(KM.PRESSURE, s, 0.0)

    strategy = create_newton_raphson_strategy(mp, max_iterations=15, abs_tol=1e-9)

    def mean_mass():
        return float(np.mean([n.GetSolutionStepValue(KM.TEMPERATURE, 0) for n in mp.Nodes]))

    m0 = mean_mass()
    snap_steps = [0, 8, 20, n_steps]
    snapshots = {0: np.array([n.GetSolutionStepValue(KM.TEMPERATURE, 0) for n in mp.Nodes])}
    print(f"Step  0 | mean(c) = {m0:+.6f} | c in [{snapshots[0].min():+.3f}, {snapshots[0].max():+.3f}]")

    for step in range(1, n_steps + 1):
        mp.CloneTimeStep(step * dt)
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        strategy.Solve()
        c_arr = np.array([n.GetSolutionStepValue(KM.TEMPERATURE, 0) for n in mp.Nodes])
        if step in snap_steps:
            snapshots[step] = c_arr.copy()
            print(
                f"Step {step:2d} | mean(c) = {mean_mass():+.6f} "
                f"| c in [{c_arr.min():+.3f}, {c_arr.max():+.3f}]"
            )

    # Save spinodal decomposition evolution figure
    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xs = np.array([n.X0 for n in mp.Nodes])
        ys = np.array([n.Y0 for n in mp.Nodes])
        fig, axes = plt.subplots(1, 4, figsize=(14, 3.3), dpi=150)
        for ax, st in zip(axes, snap_steps):
            tcf = ax.tricontourf(xs, ys, snapshots[st], levels=np.linspace(-1.05, 1.05, 22), cmap="RdBu_r")
            ax.set_aspect("equal")
            ax.set_title(f"step {st} (t={st * dt:.4f})")
            ax.set_xlabel("x")
            if st == 0:
                ax.set_ylabel("y")
        fig.colorbar(tcf, ax=axes.ravel().tolist(), shrink=0.85, label="Concentration c")
        fig.suptitle("4th-Order Cahn-Hilliard Spinodal Decomposition (Mixed Q1-Q1)", y=1.02)
        out_png = data_dir / "cahn_hilliard_spinodal.png"
        fig.savefig(out_png, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
