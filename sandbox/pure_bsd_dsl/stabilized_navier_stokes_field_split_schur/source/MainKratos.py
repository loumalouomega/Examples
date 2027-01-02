"""Pure BSD-3-Clause SandboxApplication Example 2:
2D Stabilized ASGS/PSPG/SUPG Navier-Stokes Lid-Driven Cavity with
Batched SIMD BuilderAndSolver & Field-Split Schur Preconditioner Export.

Requires ZERO FEniCSx packages (pure BSD-3-Clause).
"""

import json
import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.field_split import (
    assemble_block_system,
    generate_block_solver_parameters,
    solve_schur_preconditioned_gmres,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.stabilization import navier_stokes_asgs


def main():
    mesh = dsl.Mesh("Triangle2D3")
    V_u = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    V_p = dsl.FunctionSpace(mesh, degree=1)
    W = dsl.MixedFunctionSpace(mesh, [V_u, V_p])

    U = dsl.Coefficient(W, name="U")
    V_t = dsl.TestFunction(W, name="V_t")
    u, p = dsl.split(U)
    v, q = dsl.split(V_t)

    rho = dsl.Constant(mesh, name="rho")
    mu = dsl.Constant(mesh, name="mu")
    f_zero = dsl.as_vector([0.0, 0.0])

    # Pure-BSD Kratos-consistent ASGS (PSPG + SUPG + grad-div) Navier-Stokes
    F_ns = navier_stokes_asgs(u, p, v, q, rho, mu, f_zero, mesh) * dsl.dx

    form = SandboxForm(
        F_ns,
        unknown=U,
        variables={U: (KM.VELOCITY, KM.PRESSURE)},
        constants={rho: ("Properties", KM.DENSITY), mu: ("Properties", KM.VISCOSITY)},
        name="pure_bsd_asgs_cavity",
    )

    model = KM.Model()
    mp = model.CreateModelPart("CavityNS", 2)
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp.AddNodalSolutionStepVariable(KM.PRESSURE)
    props = mp.CreateNewProperties(1)
    props[KM.DENSITY] = 1.0
    props[KM.VISCOSITY] = 0.05  # Re = 20

    grid = create_unit_square_mesh(mp, 8, 8, "Triangle2D3", "SandboxElement2D3N", props)
    for node in mp.Nodes:
        node.AddDof(KM.VELOCITY_X)
        node.AddDof(KM.VELOCITY_Y)
        node.AddDof(KM.PRESSURE)
        if abs(node.Y0 - 1.0) < 1e-12 and 1e-12 < node.X0 < 1.0 - 1e-12:
            node.Fix(KM.VELOCITY_X)
            node.Fix(KM.VELOCITY_Y)
            node.SetSolutionStepValue(KM.VELOCITY_X, 0, 1.0)
        elif abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
            node.Fix(KM.VELOCITY_X)
            node.Fix(KM.VELOCITY_Y)
    mp.GetNode(grid[(0, 0)]).Fix(KM.PRESSURE)

    form.register(mp)

    # 1. Solve nonlinear cavity using SIMD Batched BuilderAndSolver
    strat = create_newton_raphson_strategy(
        mp, max_iterations=15, rel_tol=1e-10, abs_tol=1e-10, use_batched_builder=True
    )
    strat.Solve()

    # 2. Export disjoint per-subspace EquationId splits for block/Schur preconditioning
    split_info = form.get_field_split_indices(mp, block_names=["velocity", "pressure"])
    u_blk, p_blk = split_info["blocks"]
    print(f"[ASGS Cavity] id_source={split_info['id_source']}, total_dofs={split_info['total_dofs']}, "
          f"velocity_free={len(u_blk['free_ids'])}, pressure_free={len(p_blk['free_ids'])}")

    # 3. Demonstrate Schur-preconditioned GMRES on the linearized tangent at the converged state
    # Reset to Stokes (u=0) and verify Schur GMRES solves the linear saddle-point system
    for node in mp.Nodes:
        if not node.IsFixed(KM.VELOCITY_X):
            node.SetSolutionStepValue(KM.VELOCITY_X, 0, 0.0)
        if not node.IsFixed(KM.VELOCITY_Y):
            node.SetSolutionStepValue(KM.VELOCITY_Y, 0, 0.0)
        node.SetSolutionStepValue(KM.PRESSURE, 0, 0.0)
    props[KM.DENSITY] = 0.0  # linear Stokes step
    blk_sys = assemble_block_system(form, mp, split_info)
    sol_blocks, gmres_info = solve_schur_preconditioned_gmres(
        blk_sys["A_blocks"], blk_sys["b_blocks"], tol=1e-12
    )
    tr_params = generate_block_solver_parameters(split_info, backend="trilinos")
    print(f"[Schur GMRES] converged={gmres_info['converged']}, iters={gmres_info['iterations']}, "
          f"rel_res={gmres_info['relative_residual']:.2e}, max|u|={np.max(np.abs(sol_blocks[0])):.4f}")
    print(f"[Trilinos Block JSON] preconditioner={tr_params['preconditioner_type']}, "
          f"splits={[s['name'] for s in tr_params['field_splits']]}")


if __name__ == "__main__":
    main()
