"""Pure BSD-3-Clause SandboxApplication Example:
Strongly Coupled 2D Partitioned ALE-FSI (Fluid-Structure Interaction) with Aitken Relaxation.

Couples:
  - Fluid: stabilized ALE ASGS Navier-Stokes (`ale_navier_stokes_form`, `Triangle2D3`)
  - Mesh:  harmonic ALE mesh motion (`ale_mesh_motion_form`, `update_ale_mesh_kinematics`)
  - Solid: tensioned elastic top-wall membrane (`Line2D2`, `SandboxElementLine2D2N`)
  - Coupler: Aitken dynamically relaxed Dirichlet-Neumann `PartitionedFSICoupler`

Requires ZERO FEniCSx packages (pure BSD-3-Clause) and generates `data/ale_fsi_convergence.png`.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.ale_fsi import (
    PartitionedFSICoupler,
    ale_mesh_motion_form,
    ale_navier_stokes_form,
    generate_cosimulation_parameters,
    update_ale_mesh_kinematics,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


def main():
    nx, ny = 8, 6
    mesh_f = dsl.Mesh("Triangle2D3")
    V_vec = dsl.FunctionSpace(mesh_f, degree=1, shape=(2,))
    V_sca = dsl.FunctionSpace(mesh_f, degree=1)
    W_f = dsl.MixedFunctionSpace(mesh_f, [V_vec, V_sca])

    # 1. Harmonic ALE mesh motion form
    d_m = dsl.Coefficient(V_vec, name="d_m")
    v_m = dsl.TestFunction(V_vec, name="v_m")
    form_mesh = SandboxForm(
        ale_mesh_motion_form(mesh_f, d_m, v_m),
        unknown=d_m,
        variables={d_m: KM.MESH_DISPLACEMENT},
        name="demo_fsi_mesh_motion",
    )

    # 2. Stabilized ALE Navier-Stokes form (evaluated on current deformed coordinates)
    U = dsl.Coefficient(W_f, name="U")
    U_prev = dsl.Coefficient(W_f, name="U_prev")
    w_m = dsl.Coefficient(V_vec, name="w_m")
    V_t = dsl.TestFunction(W_f, name="V_t")
    u, p = dsl.split(U)
    u_prev, _ = dsl.split(U_prev)
    v, q = dsl.split(V_t)
    rho = dsl.Constant(mesh_f, name="rho")
    mu = dsl.Constant(mesh_f, name="mu")
    dt_c = dsl.Constant(mesh_f, name="dt")

    F_ns = ale_navier_stokes_form(mesh_f, u, p, u_prev, v, q, w_m, rho, mu, dt_c)
    form_fluid = SandboxForm(
        F_ns,
        unknown=U,
        variables={
            U: (KM.VELOCITY, KM.PRESSURE),
            U_prev: ((KM.VELOCITY, KM.PRESSURE), 1),
            w_m: KM.MESH_VELOCITY,
        },
        constants={
            rho: ("Properties", KM.DENSITY),
            mu: ("Properties", KM.VISCOSITY),
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
        },
        use_current_coordinates=True,
        name="demo_fsi_ale_ns",
    )

    # 3. 1D flexible structural top membrane along y = 1: T * w'' - k * w = -p_fluid
    mesh_s = dsl.Mesh("Line2D2")
    V_s = dsl.FunctionSpace(mesh_s, degree=1)
    w_s = dsl.Coefficient(V_s, name="w_s")
    v_s = dsl.TestFunction(V_s, name="v_s")
    p_ext = dsl.Coefficient(V_s, name="p_ext")
    T_tens = dsl.Constant(mesh_s, name="T_tens")
    k_stiff = dsl.Constant(mesh_s, name="k_stiff")
    F_struct = (
        T_tens * dsl.inner(dsl.grad(w_s), dsl.grad(v_s))
        + k_stiff * w_s * v_s
        - p_ext * v_s
    ) * dsl.dx
    form_struct = SandboxForm(
        F_struct,
        unknown=w_s,
        variables={w_s: KM.DISPLACEMENT_Y, p_ext: ("non_historical", KM.PRESSURE)},
        constants={T_tens: 2.0, k_stiff: 10.0},
        name="demo_fsi_membrane",
    )

    # Build Mesh, Fluid, and Structure ModelParts
    model = KM.Model()
    mp_mesh = model.CreateModelPart("FluidMesh", 2)
    mp_mesh.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
    props_m = mp_mesh.CreateNewProperties(1)
    create_unit_square_mesh(mp_mesh, nx, ny, "Triangle2D3", "SandboxElement2D3N", props_m)
    for nd in mp_mesh.Nodes:
        nd.AddDof(KM.MESH_DISPLACEMENT_X)
        nd.AddDof(KM.MESH_DISPLACEMENT_Y)
        if abs(nd.X0) < 1e-12 or abs(nd.X0 - 1.0) < 1e-12 or abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
            nd.Fix(KM.MESH_DISPLACEMENT_X)
            nd.Fix(KM.MESH_DISPLACEMENT_Y)
    top_mesh_nodes = sorted([nd for nd in mp_mesh.Nodes if abs(nd.Y0 - 1.0) < 1e-12], key=lambda n: n.X0)
    form_mesh.register(mp_mesh)
    strat_mesh = create_newton_raphson_strategy(mp_mesh, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)

    mp_fluid = model.CreateModelPart("Fluid", 3)
    mp_fluid.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp_fluid.AddNodalSolutionStepVariable(KM.PRESSURE)
    mp_fluid.AddNodalSolutionStepVariable(KM.MESH_DISPLACEMENT)
    mp_fluid.AddNodalSolutionStepVariable(KM.MESH_VELOCITY)
    props_f = mp_fluid.CreateNewProperties(1)
    props_f[KM.DENSITY] = 1.0
    props_f[KM.VISCOSITY] = 0.1
    create_unit_square_mesh(mp_fluid, nx, ny, "Triangle2D3", "SandboxElement2D3N", props_f)
    for nd in mp_fluid.Nodes:
        nd.AddDof(KM.VELOCITY_X)
        nd.AddDof(KM.VELOCITY_Y)
        nd.AddDof(KM.PRESSURE)
        if abs(nd.X0) < 1e-12:
            nd.Fix(KM.VELOCITY_X)
            nd.Fix(KM.VELOCITY_Y)
            nd.SetSolutionStepValue(KM.VELOCITY_X, 0, 4.0 * nd.Y0 * (1.0 - nd.Y0))
        elif abs(nd.Y0) < 1e-12 or abs(nd.Y0 - 1.0) < 1e-12:
            nd.Fix(KM.VELOCITY_X)
            nd.Fix(KM.VELOCITY_Y)
        elif abs(nd.X0 - 1.0) < 1e-12:
            nd.Fix(KM.PRESSURE)
    top_fluid_nodes = sorted([nd for nd in mp_fluid.Nodes if abs(nd.Y0 - 1.0) < 1e-12], key=lambda n: n.X0)
    dt = 0.05
    mp_fluid.ProcessInfo[KM.DELTA_TIME] = dt
    form_fluid.register(mp_fluid)
    strat_fluid = create_newton_raphson_strategy(mp_fluid, max_iterations=15, rel_tol=1e-10, abs_tol=1e-10)

    mp_struct = model.CreateModelPart("Structure", 2)
    mp_struct.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props_s = mp_struct.CreateNewProperties(1)
    s_nodes = []
    for ix in range(nx + 1):
        sn = mp_struct.CreateNewNode(ix + 1, ix / nx, 1.0, 0.0)
        sn.AddDof(KM.DISPLACEMENT_Y)
        sn.SetValue(KM.PRESSURE, 0.0)
        if ix == 0 or ix == nx:
            sn.Fix(KM.DISPLACEMENT_Y)
        s_nodes.append(sn)
    for ix in range(nx):
        mp_struct.CreateNewElement("SandboxElementLine2D2N", ix + 1, [ix + 1, ix + 2], props_s)
    form_struct.register(mp_struct)
    strat_struct = create_newton_raphson_strategy(mp_struct, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)

    # Generate CoSimulationApplication-compatible JSON for reference
    cosim_cfg = generate_cosimulation_parameters("fluid_sandbox", "structure_sandbox")
    print(f"[CoSim JSON] solver_type={cosim_cfg['solver_settings']['type']}, "
          f"solvers={list(cosim_cfg['solver_settings']['solvers'].keys())}")

    step_histories = []
    for step in range(1, 5):
        t = step * dt
        mp_mesh.CloneTimeStep(t)
        mp_fluid.CloneTimeStep(t)
        mp_fluid.ProcessInfo[KM.DELTA_TIME] = dt
        mp_struct.CloneTimeStep(t)

        # Ramp inflow smoothly
        inflow_scale = min(1.0, step / 2.0)
        for nd in mp_fluid.Nodes:
            if abs(nd.X0) < 1e-12:
                nd.SetSolutionStepValue(KM.VELOCITY_X, 0, inflow_scale * 4.0 * nd.Y0 * (1.0 - nd.Y0))

        def _solve_fluid(d_iface: np.ndarray) -> np.ndarray:
            for i, nm in enumerate(top_mesh_nodes):
                nm.SetSolutionStepValue(KM.MESH_DISPLACEMENT_Y, 0, float(d_iface[i]))
            strat_mesh.Solve()
            for nm, nf in zip(mp_mesh.Nodes, mp_fluid.Nodes):
                nf.SetSolutionStepValue(KM.MESH_DISPLACEMENT, 0, nm.GetSolutionStepValue(KM.MESH_DISPLACEMENT, 0))
            update_ale_mesh_kinematics(mp_fluid, dt, scheme="bdf1")
            for nf in top_fluid_nodes:
                wm = nf.GetSolutionStepValue(KM.MESH_VELOCITY, 0)
                nf.SetSolutionStepValue(KM.VELOCITY_X, 0, float(wm[0]))
                nf.SetSolutionStepValue(KM.VELOCITY_Y, 0, float(wm[1]))
            strat_fluid.Solve()
            return np.array([nf.GetSolutionStepValue(KM.PRESSURE, 0) for nf in top_fluid_nodes])

        def _solve_struct(p_iface: np.ndarray) -> np.ndarray:
            for i, sn in enumerate(s_nodes):
                sn.SetValue(KM.PRESSURE, float(p_iface[i]))
            strat_struct.Solve()
            return np.array([sn.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0) for sn in s_nodes])

        coupler = PartitionedFSICoupler(_solve_fluid, _solve_struct, omega_init=0.5, tol=1e-9, max_iterations=25)
        d_init = np.array([sn.GetSolutionStepValue(KM.DISPLACEMENT_Y, 1) for sn in s_nodes])
        d_conv, p_conv, info = coupler.solve_step(d_init)
        hist = info["residual_history"]
        step_histories.append((step, hist))
        print(f"Step {step} (t={t:.2f}) | iters={info['iterations']:2d} | "
              f"final_res={hist[-1]:.2e} | max|d_y|={np.max(np.abs(d_conv)):.4e} | max|p|={np.max(np.abs(p_conv)):.4f}")

    # Plot Aitken convergence & deformed fluid domain with velocity magnitude
    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)

    for step, hist in step_histories:
        ax1.semilogy(range(1, len(hist) + 1), hist, "o-", lw=1.8, label=f"Step {step} (t={step*dt:.2f}s)")
    ax1.axhline(1e-9, color="k", ls="--", lw=1.0, label="Tolerance $10^{-9}$")
    ax1.set_xlabel("Aitken Coupling Iteration")
    ax1.set_ylabel("Interface Displacement Residual $\\|r_k\\|_2$")
    ax1.set_title("Partitioned ALE-FSI: Aitken Convergence")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(fontsize=8.5)

    # Exaggerate wall displacement by 8x for visual clarity on deformed fluid mesh
    scale = 8.0
    xs = np.array([nd.X0 + scale * (nd.X - nd.X0) for nd in mp_fluid.Nodes])
    ys = np.array([nd.Y0 + scale * (nd.Y - nd.Y0) for nd in mp_fluid.Nodes])
    umag = np.array([
        np.hypot(nd.GetSolutionStepValue(KM.VELOCITY_X, 0), nd.GetSolutionStepValue(KM.VELOCITY_Y, 0))
        for nd in mp_fluid.Nodes
    ])
    id_to_idx = {nd.Id: i for i, nd in enumerate(mp_fluid.Nodes)}
    tris = np.array([[id_to_idx[nd.Id] for nd in elem.GetGeometry()] for elem in mp_fluid.Elements])
    triang = mtri.Triangulation(xs, ys, tris)
    cf = ax2.tricontourf(triang, umag, levels=24, cmap="viridis")
    ax2.triplot(triang, color="w", lw=0.35, alpha=0.5)
    top_x = [nd.X0 for nd in top_fluid_nodes]
    top_y = [nd.Y0 + scale * (nd.Y - nd.Y0) for nd in top_fluid_nodes]
    ax2.plot(top_x, top_y, "r-", lw=2.4, label=f"Flexible Wall ({scale:.0f}× disp)")
    ax2.set_aspect("equal")
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title(r"Deformed ALE Fluid Mesh & Velocity $|\mathbf{u}|$")
    ax2.legend(loc="lower right", fontsize=8.5)
    fig.colorbar(cf, ax=ax2, label=r"$|\mathbf{u}|$")

    fig.tight_layout()
    out_png = data_dir / "ale_fsi_convergence.png"
    fig.savefig(out_png)
    print(f"Saved figure -> {out_png}")


if __name__ == "__main__":
    main()
