"""3D Quadratic (Tetrahedra3D10) Transient Elastodynamics Wave Propagation.

Demonstrates:
- High-order 3D quadratic 10-node tetrahedra (Tetrahedra3D10) + 6-node triangular facets (Triangle3D6)
- Second-order implicit time integration for elastodynamics:
    rho * (u - 2*u_n + u_{n-1}) / dt^2 - div(sigma(u)) = 0
  reading (DISPLACEMENT, 1) and (DISPLACEMENT, 2) from Kratos buffer size 3
- Time-varying Gaussian impulse traction on x = 0 via ds(1) and ProcessInfo[TIME]
- Verification of elastic P-wave front speed c_p = sqrt((lambda + 2*mu) / rho)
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


def create_bar_tet10_mesh(mp, lx, ly, lz, nx, ny, nz, elem_name, cond_name, props):
    """Build a structured Tetrahedra3D10 bar on [0, lx] x [0, ly] x [0, lz] and x=0 Triangle3D6 facets."""
    gx, gy, gz = 2 * nx, 2 * ny, 2 * nz
    nid = {}
    idx = 1
    for k in range(gz + 1):
        z = lz * k / gz
        for j in range(gy + 1):
            y = ly * j / gy
            for i in range(gx + 1):
                x = lx * i / gx
                mp.CreateNewNode(idx, x, y, z)
                nid[(i, j, k)] = idx
                idx += 1

    # Kuhn 6-tet decomposition of each cube with Kratos Tetrahedra3D10 mid-edge ordering:
    # edges: (0,1), (1,2), (2,0), (0,3), (1,3), (2,3)
    tet_corners = [
        ((0, 0, 0), (2, 0, 0), (2, 2, 0), (2, 2, 2)),
        ((0, 0, 0), (2, 2, 0), (0, 2, 0), (2, 2, 2)),
        ((0, 0, 0), (0, 2, 0), (0, 2, 2), (2, 2, 2)),
        ((0, 0, 0), (0, 2, 2), (0, 0, 2), (2, 2, 2)),
        ((0, 0, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2)),
        ((0, 0, 0), (2, 0, 2), (2, 0, 0), (2, 2, 2)),
    ]
    edge_pairs = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]

    eid = 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                i0, j0, k0 = 2 * i, 2 * j, 2 * k
                for verts in tet_corners:
                    gverts = [(i0 + vx, j0 + vy, k0 + vz) for (vx, vy, vz) in verts]
                    conn = [nid[v] for v in gverts]
                    for a, b in edge_pairs:
                        mid = (
                            (gverts[a][0] + gverts[b][0]) // 2,
                            (gverts[a][1] + gverts[b][1]) // 2,
                            (gverts[a][2] + gverts[b][2]) // 2,
                        )
                        conn.append(nid[mid])
                    mp.CreateNewElement(elem_name, eid, conn, props)
                    eid += 1

    # Triangle3D6 conditions on x = 0 face (corners: v0, v1, v2; midsides: (0,1), (1,2), (2,0))
    left_mp = mp.CreateSubModelPart("LeftImpulse")
    cid = 1
    for k in range(nz):
        for j in range(ny):
            j0, k0 = 2 * j, 2 * k
            tri1 = [
                nid[(0, j0, k0)],
                nid[(0, j0 + 2, k0)],
                nid[(0, j0 + 2, k0 + 2)],
                nid[(0, j0 + 1, k0)],
                nid[(0, j0 + 2, k0 + 1)],
                nid[(0, j0 + 1, k0 + 1)],
            ]
            tri2 = [
                nid[(0, j0, k0)],
                nid[(0, j0 + 2, k0 + 2)],
                nid[(0, j0, k0 + 2)],
                nid[(0, j0 + 1, k0 + 1)],
                nid[(0, j0 + 1, k0 + 2)],
                nid[(0, j0, k0 + 1)],
            ]
            for fconn in (tri1, tri2):
                cond = mp.CreateNewCondition(cond_name, cid, fconn, props)
                left_mp.AddCondition(cond)
                for node_id in fconn:
                    left_mp.AddNode(mp.GetNode(node_id), 0)
                cid += 1
    return left_mp


def main():
    Lx, Ly, Lz = 4.0, 0.5, 0.5
    nx, ny, nz = 12, 1, 1  # 72 Tetrahedra3D10 elements (quadratic)
    E_val = 100.0
    nu_val = 0.25
    rho_val = 1.0

    lam_val = E_val * nu_val / ((1.0 + nu_val) * (1.0 - 2.0 * nu_val))
    mu_val = E_val / (2.0 * (1.0 + nu_val))
    c_p = math.sqrt((lam_val + 2.0 * mu_val) / rho_val)  # theoretical P-wave speed (~10.95)

    t_end = 0.28
    n_steps = 28
    dt = t_end / n_steps

    # 1. 3D Elastodynamics weak form on Tetrahedra3D10
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 2, shape=(3,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "tetrahedron", 2, shape=(3,)))

    u = ufl.Coefficient(V)
    u_n = ufl.Coefficient(V)
    u_nm1 = ufl.Coefficient(V)
    v = ufl.TestFunction(V)

    rho_c = ufl.Constant(mesh)
    E_c = ufl.Constant(mesh)
    nu_c = ufl.Constant(mesh)
    dt_c = ufl.Constant(mesh)
    t_c = ufl.Constant(mesh)

    lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
    mu = E_c / (2.0 * (1.0 + nu_c))
    eps = ufl.sym(ufl.grad(u))
    sigma = lam * ufl.tr(eps) * ufl.Identity(3) + 2.0 * mu * eps

    # Smooth Gaussian longitudinal traction pulse peaking at t0 = 0.05
    t_pulse = 1.0 * ufl.exp(-((t_c - 0.05) / 0.02) ** 2)
    traction = ufl.as_vector([t_pulse, 0.0, 0.0])

    acc = (u - 2.0 * u_n + u_nm1) / (dt_c ** 2)
    F_wave = (
        rho_c * ufl.dot(acc, v) + ufl.inner(sigma, ufl.sym(ufl.grad(v)))
    ) * ufl.dx - ufl.dot(traction, v) * ufl.ds(1)

    # 2. Build ModelPart
    model = KM.Model()
    mp = model.CreateModelPart("Wave3DTet10")
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.GetProperties()[1]
    props.SetValue(KM.DENSITY, rho_val)
    props.SetValue(KM.YOUNG_MODULUS, E_val)
    props.SetValue(KM.POISSON_RATIO, nu_val)

    form = SandboxForm(
        F_wave,
        unknown=u,
        variables={
            u: KM.DISPLACEMENT,
            u_n: (KM.DISPLACEMENT, 1),
            u_nm1: (KM.DISPLACEMENT, 2),
        },
        constants={
            rho_c: ("Properties", KM.DENSITY),
            E_c: ("Properties", KM.YOUNG_MODULUS),
            nu_c: ("Properties", KM.POISSON_RATIO),
            dt_c: ("ProcessInfo", KM.DELTA_TIME),
            t_c: ("ProcessInfo", KM.TIME),
        },
        metadata={"quadrature_degree": 4},
        name="elastodynamics_3d_tet10_wave",
    )
    form.compile()
    left_mp = create_bar_tet10_mesh(
        mp, Lx, Ly, Lz, nx, ny, nz, form.element_name, form.condition_name, props
    )
    form.register(mp, properties=props, boundary_sub_model_parts={1: left_mp})
    mp.SetBufferSize(3)
    mp.ProcessInfo[KM.DELTA_TIME] = dt
    mp.ProcessInfo[KM.TIME] = 0.0

    for dv in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
        KM.VariableUtils().AddDof(dv, mp)

    # Roller guides on lateral walls (pure 1D P-wave propagation) + fixed far end x = Lx
    for n in mp.Nodes:
        if abs(n.Y0) < 1e-12 or abs(n.Y0 - Ly) < 1e-12:
            n.Fix(KM.DISPLACEMENT_Y)
        if abs(n.Z0) < 1e-12 or abs(n.Z0 - Lz) < 1e-12:
            n.Fix(KM.DISPLACEMENT_Z)
        if abs(n.X0 - Lx) < 1e-12:
            n.Fix(KM.DISPLACEMENT_X)

    strategy = create_newton_raphson_strategy(mp, max_iterations=5, abs_tol=1e-11)

    # 3. Time loop and P-wave front tracking along the bar centerline
    cl_nodes = sorted(
        [n for n in mp.Nodes if abs(n.Y0 - 0.5 * Ly) < 1e-6 and abs(n.Z0 - 0.5 * Lz) < 1e-6],
        key=lambda n: n.X0,
    )
    x_cl = np.array([n.X0 for n in cl_nodes])
    snap_steps = [10, 16, 22, 28]
    snaps = {}

    print(f"Theoretical P-wave speed c_p = {c_p:.3f}")
    for step in range(1, n_steps + 1):
        t = step * dt
        mp.CloneTimeStep(t)
        mp.ProcessInfo[KM.TIME] = t
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        strategy.Solve()
        if step in snap_steps:
            vx = np.array([
                (n.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) - n.GetSolutionStepValue(KM.DISPLACEMENT_X, 1)) / dt
                for n in cl_nodes
            ])
            snaps[t] = vx
            x_peak = float(x_cl[int(np.argmax(vx))])
            x_theory = max(0.0, c_p * (t - 0.05))
            print(f"t = {t:.2f} s | max(vx) = {vx.max():.5f} | x_peak = {x_peak:.2f} | c_p*(t-t0) = {x_theory:.2f}")

    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.5, 4.4), dpi=150)
        for t_val, vx in snaps.items():
            ax.plot(x_cl, vx, "o-", ms=3, lw=2, label=f"t = {t_val:.2f} s")
        ax.set_xlabel("Bar Axial Coordinate x")
        ax.set_ylabel("Axial Velocity $v_x = \\partial u_x / \\partial t$")
        ax.set_title(f"3D Quadratic Tetrahedra3D10 P-Wave Propagation ($c_p = {c_p:.2f}$)")
        ax.grid(True, alpha=0.3)
        ax.legend()
        fig.tight_layout()
        out_png = data_dir / "elastodynamics_3d_tet10_wave.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
