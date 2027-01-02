"""Pure BSD-3-Clause SandboxApplication Example 3:
Elastodynamics (Separate Mass/Damping + Bossak / Kratos::Future Contract)
and Automatic Discrete Adjoint Parameter & Shape Sensitivities.

Requires ZERO FEniCSx packages (pure BSD-3-Clause).
"""

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)
from KratosMultiphysics.SandboxApplication.sensitivities import SandboxAdjointSensitivity


def run_elastodynamics():
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    du = dsl.TrialFunction(V, name="du")
    v = dsl.TestFunction(V, name="v")

    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    rho = dsl.Constant(mesh, name="rho")
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u

    F_stiff = dsl.inner(sigma, eps_v) * dsl.dx
    M_form = rho * dsl.inner(du, v) * dsl.dx
    D_form = 0.01 * rho * dsl.inner(du, v) * dsl.dx

    form = SandboxForm(
        F_stiff,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={
            E: ("Properties", KM.YOUNG_MODULUS),
            nu: ("Properties", KM.POISSON_RATIO),
            rho: ("Properties", KM.DENSITY),
        },
        mass_form=M_form,
        damping_form=D_form,
        name="pure_bsd_elastodynamics_q4",
    )

    model = KM.Model()
    mp = model.CreateModelPart("DynBar", 3)
    mp.ProcessInfo[KM.DOMAIN_SIZE] = 2
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KM.VELOCITY)
    mp.AddNodalSolutionStepVariable(KM.ACCELERATION)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 1.0e4
    props[KM.POISSON_RATIO] = 0.25
    props[KM.DENSITY] = 1.0

    create_unit_square_mesh(mp, 4, 2, "Quadrilateral2D4", "SandboxElement2D4N", props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X)
        node.AddDof(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
        else:
            node.SetSolutionStepValue(KM.VELOCITY_X, 0, 0.1 * node.X0)

    form.register(mp)
    scheme = KM.ResidualBasedBossakDisplacementScheme(0.0)
    bns = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    conv = KM.ResidualCriteria(1e-10, 1e-10)
    conv.SetEchoLevel(0)
    strat = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, conv, bns, 10, False, True, False)
    strat.SetEchoLevel(0)
    strat.Initialize()

    dt = 0.01
    for step in range(1, 6):
        mp.CloneTimeStep(step * dt)
        mp.ProcessInfo[KM.DELTA_TIME] = dt
        strat.Solve()
    tip_ux = max(node.GetSolutionStepValue(KM.DISPLACEMENT_X, 0) for node in mp.Nodes)
    print(f"[Elastodynamics Bossak] 5 steps (dt={dt}), max tip u_x={tip_ux:.6e}")


def run_adjoint_sensitivities():
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1, shape=(2,))
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    E = dsl.Constant(mesh, name="E")
    nu = dsl.Constant(mesh, name="nu")
    bx = dsl.Constant(mesh, name="bx")

    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    eps_u = dsl.sym(dsl.grad(u))
    eps_v = dsl.sym(dsl.grad(v))
    sigma = lam * dsl.tr(eps_u) * dsl.Identity(2) + 2.0 * mu * eps_u
    b_vec = dsl.as_vector([bx, 0.0])

    F = (dsl.inner(sigma, eps_v) - dsl.inner(b_vec, v)) * dsl.dx
    J_compliance = dsl.inner(b_vec, u) * dsl.dx

    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.DISPLACEMENT},
        constants={
            E: ("Properties", KM.YOUNG_MODULUS),
            nu: ("Properties", KM.POISSON_RATIO),
            bx: ("Properties", KM.BODY_FORCE_X),
        },
        parameter_sensitivities=[E],
        shape_sensitivity=True,
        name="pure_bsd_adjoint_compliance",
    )

    model = KM.Model()
    mp = model.CreateModelPart("AdjointPlate", 2)
    mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    props = mp.CreateNewProperties(1)
    props[KM.YOUNG_MODULUS] = 1.0e4
    props[KM.POISSON_RATIO] = 0.3
    props[KM.BODY_FORCE_X] = 50.0
    create_unit_square_mesh(mp, 4, 4, "Quadrilateral2D4", "SandboxElement2D4N", props)
    for node in mp.Nodes:
        node.AddDof(KM.DISPLACEMENT_X)
        node.AddDof(KM.DISPLACEMENT_Y)
        if abs(node.X0) < 1e-12:
            node.Fix(KM.DISPLACEMENT_X)
            node.Fix(KM.DISPLACEMENT_Y)
    form.register(mp)
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Solve()

    adj = SandboxAdjointSensitivity(
        form, J_compliance, design_parameters=[E], shape_sensitivity=True
    )
    C_val = adj.evaluate_objective(mp)
    lam_adj, dof_map = adj.solve_adjoint(mp)
    param_grads = adj.compute_parameter_sensitivities(mp, lam_adj, dof_map)
    shape_grads = adj.compute_shape_sensitivities(mp, lam_adj, dof_map, store_on_nodes=True)
    dC_dE = param_grads["YOUNG_MODULUS"]
    # Exact analytical identity for linear elasticity compliance: dC/dE = -C / E
    exact_dC_dE = -C_val / props[KM.YOUNG_MODULUS]
    rel_err = abs(dC_dE - exact_dC_dE) / abs(exact_dC_dE)
    max_shape_grad = max(np.linalg.norm(g) for g in shape_grads.values())
    print(f"[Adjoint Sensitivity] Compliance C={C_val:.6e}, dC/dE={dC_dE:.6e} "
          f"(exact={exact_dC_dE:.6e}, rel_err={rel_err:.2e}), max|dC/dX|={max_shape_grad:.4e}")


if __name__ == "__main__":
    run_elastodynamics()
    run_adjoint_sensitivities()
