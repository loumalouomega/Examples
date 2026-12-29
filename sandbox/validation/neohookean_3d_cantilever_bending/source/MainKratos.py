"""3D Large-Deformation Compressible Neo-Hookean Cantilever Beam (Hexahedra3D8).

Demonstrates:
- Total Lagrangian finite-strain hyperelasticity via UFL automatic differentiation
- 3D hexahedral elements (Hexahedra3D8) with tagged exterior facet traction ds(1)
- Incremental load stepping with Kratos ResidualBasedNewtonRaphsonStrategy
- Comparison of finite-strain tip deflection against small-strain Euler-Bernoulli theory
"""

from pathlib import Path
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.SandboxApplication as Sandbox
import basix.ufl
import ufl

from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS
from KratosMultiphysics.SandboxApplication.problem import create_newton_raphson_strategy


def create_box_hex8_mesh(mp, lx, ly, lz, nx, ny, nz, elem_name, cond_name, props):
    """Build a structured Hexahedra3D8 mesh on [0, lx] x [0, ly] x [0, lz] and tip facet sub-model-part."""
    nid = {}
    idx = 1
    for k in range(nz + 1):
        z = lz * k / nz
        for j in range(ny + 1):
            y = ly * j / ny
            for i in range(nx + 1):
                x = lx * i / nx
                mp.CreateNewNode(idx, x, y, z)
                nid[(i, j, k)] = idx
                idx += 1

    eid = 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                conn = [
                    nid[(i, j, k)],
                    nid[(i + 1, j, k)],
                    nid[(i + 1, j + 1, k)],
                    nid[(i, j + 1, k)],
                    nid[(i, j, k + 1)],
                    nid[(i + 1, j, k + 1)],
                    nid[(i + 1, j + 1, k + 1)],
                    nid[(i, j + 1, k + 1)],
                ]
                mp.CreateNewElement(elem_name, eid, conn, props)
                eid += 1

    # Exterior facet conditions on the free tip x = lx (Quadrilateral3D4)
    tip_mp = mp.CreateSubModelPart("FreeTipTraction")
    cid = 1
    for k in range(nz):
        for j in range(ny):
            fconn = [
                nid[(nx, j, k)],
                nid[(nx, j + 1, k)],
                nid[(nx, j + 1, k + 1)],
                nid[(nx, j, k + 1)],
            ]
            cond = mp.CreateNewCondition(cond_name, cid, fconn, props)
            tip_mp.AddCondition(cond)
            for node_id in fconn:
                tip_mp.AddNode(mp.GetNode(node_id), 0)
            cid += 1
    return tip_mp


def main():
    # Geometry & material: slender 3D beam [0, 4] x [0, 0.4] x [0, 0.4]
    Lx, Ly, Lz = 4.0, 0.4, 0.4
    nx, ny, nz = 12, 2, 2
    E_val = 1.0e5
    nu_val = 0.3
    max_traction = -120.0  # downward shear traction on x = Lx
    n_load_steps = 8

    # 1. Define Total Lagrangian compressible neo-Hookean weak form in UFL
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "hexahedron", 1, shape=(3,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "hexahedron", 1, shape=(3,)))
    u = ufl.Coefficient(V)
    v = ufl.TestFunction(V)

    E_c = ufl.Constant(mesh)
    nu_c = ufl.Constant(mesh)
    t_tip = ufl.Constant(mesh, shape=(3,))

    mu = E_c / (2.0 * (1.0 + nu_c))
    lam = E_c * nu_c / ((1.0 + nu_c) * (1.0 - 2.0 * nu_c))
    I = ufl.Identity(3)
    F_def = I + ufl.grad(u)
    J_det = ufl.det(F_def)
    I_c = ufl.tr(F_def.T * F_def)
    psi = 0.5 * mu * (I_c - 3.0) - mu * ufl.ln(J_det) + 0.5 * lam * (ufl.ln(J_det) ** 2)

    F_res = ufl.derivative(psi * ufl.dx, u, v) - ufl.dot(t_tip, v) * ufl.ds(1)

    # 2. Build Kratos ModelPart, compile & register SandboxForm
    model = KM.Model()
    mp = model.CreateModelPart("Cantilever3D")
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.GetProperties()[1]
    props.SetValue(KM.YOUNG_MODULUS, E_val)
    props.SetValue(KM.POISSON_RATIO, nu_val)
    props.SetValue(KM.FORCE, KM.Array3([0.0, 0.0, 0.0]))

    form = SandboxForm(
        F_res,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={
            E_c: ("Properties", KM.YOUNG_MODULUS),
            nu_c: ("Properties", KM.POISSON_RATIO),
            t_tip: ("Properties", KM.FORCE),
        },
        metadata={"quadrature_degree": 3},
        name="neohookean_3d_cantilever_hex8",
    )
    form.compile()

    tip_mp = create_box_hex8_mesh(
        mp, Lx, Ly, Lz, nx, ny, nz, form.element_name, form.condition_name, props
    )
    form.register(mp, properties=props, boundary_sub_model_parts={1: tip_mp})

    for dv in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z):
        KM.VariableUtils().AddDof(dv, mp)

    # Clamp x = 0 face
    for node in mp.Nodes:
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
            node.Fix(KM.DISPLACEMENT_Z)

    tip_center = min(
        mp.Nodes,
        key=lambda n: (n.X0 - Lx) ** 2 + (n.Y0 - 0.5 * Ly) ** 2 + (n.Z0 - 0.5 * Lz) ** 2,
    )

    strategy = create_newton_raphson_strategy(
        mp, max_iterations=20, rel_tol=1e-9, abs_tol=1e-10
    )

    # 3. Incremental load stepping
    I_beam = Lz * (Ly ** 3) / 12.0
    area_tip = Ly * Lz
    loads = [0.0]
    ux_hist = [0.0]
    uy_hist = [0.0]
    uy_lin_hist = [0.0]

    print(f"{'Step':>4} | {'Total Load F':>12} | {'Tip ux':>11} | {'Tip uy (NL)':>12} | {'Tip uy (Lin EB)':>15}")
    print("-" * 66)
    for step in range(1, n_load_steps + 1):
        frac = step / n_load_steps
        ty = frac * max_traction
        props.SetValue(KM.FORCE, KM.Array3([0.0, ty, 0.0]))
        strategy.Solve()

        F_tot = ty * area_tip
        ux_t = tip_center.GetSolutionStepValue(KM.DISPLACEMENT_X)
        uy_t = tip_center.GetSolutionStepValue(KM.DISPLACEMENT_Y)
        uy_eb = F_tot * (Lx ** 3) / (3.0 * E_val * I_beam)

        loads.append(-F_tot)
        ux_hist.append(ux_t)
        uy_hist.append(uy_t)
        uy_lin_hist.append(uy_eb)
        print(f"{step:4d} | {F_tot:12.3f} | {ux_t:11.6f} | {uy_t:12.6f} | {uy_eb:15.6f}")

    # 4. Save figures to ../data/ if matplotlib is available
    data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), dpi=150)

        # Left: Load-deflection curve (geometric stiffening vs linear Euler-Bernoulli)
        ax1.plot(loads, [-v for v in uy_hist], "o-", lw=2, label="Neo-Hookean 3D (Hexahedra3D8)")
        ax1.plot(loads, [-v for v in uy_lin_hist], "--", lw=1.8, label="Linear Euler-Bernoulli")
        ax1.set_xlabel("Downward Tip Load |F|")
        ax1.set_ylabel("Tip Vertical Deflection |uy|")
        ax1.set_title("Load-Deflection Response (Large Deformation)")
        ax1.grid(True, alpha=0.3)
        ax1.legend()

        # Right: Deformed centerline profile (x + ux, y + uy) on z = Lz/2, y = Ly/2
        cl_nodes = sorted(
            [n for n in mp.Nodes if abs(n.Y0 - 0.5 * Ly) < 1e-6 and abs(n.Z0 - 0.5 * Lz) < 1e-6],
            key=lambda n: n.X0,
        )
        x0 = [n.X0 for n in cl_nodes]
        y0 = [n.Y0 for n in cl_nodes]
        xd = [n.X0 + n.GetSolutionStepValue(KM.DISPLACEMENT_X) for n in cl_nodes]
        yd = [n.Y0 + n.GetSolutionStepValue(KM.DISPLACEMENT_Y) for n in cl_nodes]
        ax2.plot(x0, y0, "k--", lw=1.5, label="Reference centerline")
        ax2.plot(xd, yd, "s-", lw=2.2, color="#1f77b4", label="Deformed centerline (step 8)")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.set_title("Deformed Beam Centerline (True 1:1 Scale)")
        ax2.set_aspect("equal", adjustable="datalim")
        ax2.grid(True, alpha=0.3)
        ax2.legend()

        fig.tight_layout()
        out_png = data_dir / "cantilever_3d_results.png"
        fig.savefig(out_png)
        plt.close(fig)
        print(f"Saved plot to {out_png}")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
