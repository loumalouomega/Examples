"""Pure BSD-3-Clause SandboxApplication Example 4:
Partitioned ALE-FSI (Aitken Relaxation) + Level-Set Cut-FEM & Non-Matching Mortar Interface.

Requires ZERO FEniCSx packages (pure BSD-3-Clause).
"""

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.SandboxApplication import dsl
from KratosMultiphysics.SandboxApplication.ale_fsi import (
    PartitionedFSICoupler,
    ale_mesh_motion_form,
    ale_navier_stokes_form,
    update_ale_mesh_kinematics,
    update_mesh_coordinates,
)
from KratosMultiphysics.SandboxApplication.forms import SandboxForm
from KratosMultiphysics.SandboxApplication.immersed_mortar import (
    apply_level_set_cut_quadrature,
    link_non_matching_interface,
)
from KratosMultiphysics.SandboxApplication.problem import (
    create_newton_raphson_strategy,
    create_unit_square_mesh,
)


def run_cutfem_demo():
    """Tilted level-set Cut-FEM Poisson patch test with immersed Nitsche boundary condition."""
    mesh = dsl.Mesh("Triangle2D3")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    gamma = dsl.Constant(mesh, name="gamma")
    x_coord = dsl.SpatialCoordinate(mesh)
    n = dsl.FacetNormal(mesh)
    h = dsl.CellDiameter(mesh)
    u_exact_expr = 2.0 * x_coord[0] - 3.0 * x_coord[1] + 1.0

    F = (
        k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
        + (
            -k * dsl.inner(dsl.grad(u), n) * v
            - k * dsl.inner(dsl.grad(v), n) * (u - u_exact_expr)
            + (gamma * k / h) * (u - u_exact_expr) * v
        ) * dsl.ds(1)
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name="pure_bsd_cutfem_demo",
    )

    model = KM.Model()
    mp = model.CreateModelPart("CutFEM", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.0
    props[KM.PENALTY_COEFFICIENT] = 50.0
    create_unit_square_mesh(mp, 6, 6, "Triangle2D3", "SandboxElement2D3N", props)
    for node in mp.Nodes:
        node.AddDof(KM.TEMPERATURE)

    # Tilted straight interface: phi(x,y) = x + 0.35*y - 0.65 (physical domain: phi <= 0)
    phi_fn = lambda x, y: x + 0.35 * y - 0.65
    cut_info = apply_level_set_cut_quadrature(
        mp, phi_fn, geometry_name="Triangle2D3", interface_subdomain_id=1, properties=props
    )

    inactive = set(cut_info["inactive_node_ids"])
    for node in mp.Nodes:
        in_outside_only = (int(node.Id) in inactive)
        on_outer = (
            abs(node.X0) < 1e-12
            or abs(node.Y0) < 1e-12
            or abs(node.Y0 - 1.0) < 1e-12
        )
        if in_outside_only or on_outer:
            node.Fix(KM.TEMPERATURE)
            val = 0.0 if in_outside_only else (2.0 * node.X0 - 3.0 * node.Y0 + 1.0)
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, val)

    form.register(mp)
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Solve()

    active_errs = [
        abs(node.GetSolutionStepValue(KM.TEMPERATURE, 0) - (2.0 * node.X0 - 3.0 * node.Y0 + 1.0))
        for node in mp.Nodes
        if int(node.Id) not in inactive
    ]
    print(f"[Cut-FEM Nitsche] inside={len(cut_info['inside_elements'])}, "
          f"cut={len(cut_info['cut_elements'])}, outside={len(cut_info['outside_elements'])}, "
          f"max_patch_err={max(active_errs):.2e}")


def run_non_matching_mortar_demo():
    """Non-matching 3x3 vs 5x5 Quadrilateral2D4 Mortar/Nitsche interface patch test."""
    mesh = dsl.Mesh("Quadrilateral2D4")
    V = dsl.FunctionSpace(mesh, degree=1)
    u = dsl.Coefficient(V, name="u")
    v = dsl.TestFunction(V, name="v")
    k = dsl.Constant(mesh, name="k")
    gamma = dsl.Constant(mesh, name="gamma")
    n_p = dsl.restrict(dsl.FacetNormal(mesh), "+")
    h_avg = dsl.avg(dsl.CellDiameter(mesh))

    F = (
        k * dsl.inner(dsl.grad(u), dsl.grad(v)) * dsl.dx
        + (
            -k * dsl.inner(dsl.avg(dsl.grad(u)), n_p) * dsl.jump(v)
            - k * dsl.inner(dsl.avg(dsl.grad(v)), n_p) * dsl.jump(u)
            + (gamma * k / h_avg) * dsl.jump(u) * dsl.jump(v)
        ) * dsl.dS(1)
    )
    form = SandboxForm(
        F,
        unknown=u,
        variables={u: KM.TEMPERATURE},
        constants={k: ("Properties", KM.CONDUCTIVITY), gamma: ("Properties", KM.PENALTY_COEFFICIENT)},
        allow_custom_quadrature=True,
        name="pure_bsd_mortar_q4",
    )

    model = KM.Model()
    mp = model.CreateModelPart("MortarQ4", 2)
    mp.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    props = mp.CreateNewProperties(1)
    props[KM.CONDUCTIVITY] = 1.0
    props[KM.PENALTY_COEFFICIENT] = 20.0

    # Left [0, 0.5]x[0, 1] with 3x3 Q4; Right [0.5, 1]x[0, 1] with 5x5 Q4 (non-matching nodes on x=0.5)
    nid = 1
    eid = 1
    left_mp = mp.CreateSubModelPart("Left")
    right_mp = mp.CreateSubModelPart("Right")
    for sub, x0, x1, nx, ny in ((left_mp, 0.0, 0.5, 3, 3), (right_mp, 0.5, 1.0, 5, 5)):
        grid = {}
        for j in range(ny + 1):
            y = j / ny
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * (i / nx)
                node = mp.CreateNewNode(nid, x, y, 0.0)
                node.AddDof(KM.TEMPERATURE)
                sub.AddNode(node, 0)
                grid[(i, j)] = nid
                nid += 1
        for j in range(ny):
            for i in range(nx):
                elem = mp.CreateNewElement(
                    "SandboxElement2D4N", eid,
                    [grid[(i, j)], grid[(i + 1, j)], grid[(i + 1, j + 1)], grid[(i, j + 1)]],
                    props,
                )
                sub.AddElement(elem, 0)
                eid += 1

    for node in mp.Nodes:
        if abs(node.X0) < 1e-12 or abs(node.X0 - 1.0) < 1e-12 or abs(node.Y0) < 1e-12 or abs(node.Y0 - 1.0) < 1e-12:
            node.Fix(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.TEMPERATURE, 0, 3.0 * node.X0 - 2.0 * node.Y0 + 1.0)

    mortar_conds = link_non_matching_interface(
        mp,
        list(left_mp.Elements),
        list(right_mp.Elements),
        geometry_name="Quadrilateral2D4",
        interface_axis=0,
        interface_coord=0.5,
        subdomain_id=1,
        properties=props,
    )
    form.register(mp, link_interior_facets=False)
    strat = create_newton_raphson_strategy(mp, max_iterations=5, rel_tol=1e-12, abs_tol=1e-12)
    strat.Solve()

    max_err = max(
        abs(node.GetSolutionStepValue(KM.TEMPERATURE, 0) - (3.0 * node.X0 - 2.0 * node.Y0 + 1.0))
        for node in mp.Nodes
    )
    print(f"[Non-Matching Mortar Q4] pairs={len(mortar_conds)}, max_patch_err={max_err:.2e}")


if __name__ == "__main__":
    run_cutfem_demo()
    run_non_matching_mortar_demo()
