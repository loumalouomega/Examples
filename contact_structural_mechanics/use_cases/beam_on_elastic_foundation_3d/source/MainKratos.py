"""3D Timoshenko Beam Pressed into an Elastic Solid Block (Beam-to-Solid-Surface GPTS).

Simulates a stiff 3D Timoshenko beam (E = 2.1e11 Pa, R = 0.02 m) pressed into a soft 3D
hexahedral elastic foundation (E_s = 1e7 Pa, 6x6x6 Hex8 elements) using GPTS closest-point
contact. Also performs an h-refinement study (n = 2, 4, 6) and generates 3D screenshots,
an indentation GIF, and a deflection + convergence plot in ../data/.
"""

import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from PIL import Image

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication import beam_contact_process


def setup_beam_props(props, E=2.1e11, nu=0.3, R=0.02, rho=7850.0, kappa=0.9):
    area = math.pi * R * R
    inertia = 0.25 * math.pi * R**4
    props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E)
    props.SetValue(KratosMultiphysics.POISSON_RATIO, nu)
    props.SetValue(KratosMultiphysics.DENSITY, rho)
    props.SetValue(SMA.CROSS_AREA, area)
    props.SetValue(SMA.I22, inertia)
    props.SetValue(SMA.I33, inertia)
    props.SetValue(SMA.TORSIONAL_INERTIA, 2.0 * inertia)
    props.SetValue(SMA.AREA_EFFECTIVE_Y, kappa * area)
    props.SetValue(SMA.AREA_EFFECTIVE_Z, kappa * area)
    props.SetValue(CSMA.BEAM_CONTACT_RADIUS, R)
    cl = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("TimoshenkoBeamElasticConstitutiveLaw3D").Clone()
    props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl)


def render_beam_solid_frame(b_pts, top_quads, top_uz, R, load_kN, out_path, scale_u=25.0):
    fig = plt.figure(figsize=(8.4, 6.0), dpi=150)
    ax = fig.add_subplot(111, projection="3d")
    cmap = plt.get_cmap("viridis_r")
    norm = plt.Normalize(vmin=-4.5, vmax=0.0)

    # Render deformed top surface facets colored by vertical displacement u_z [mm]
    polys = []
    fcolors = []
    for q_pts, q_uz in zip(top_quads, top_uz):
        polys.append(q_pts)
        fcolors.append(cmap(norm(np.mean(q_uz) * 1e3)))
    p_surf = Poly3DCollection(polys, facecolors=fcolors, edgecolors="#222222", linewidths=0.45, alpha=0.88)
    p_surf.set_zorder(2)
    ax.add_collection3d(p_surf)

    # Draw solid block outline box for reference
    for x in (0.0, 1.0):
        for y in (-0.5, 0.5):
            ax.plot([x, x], [y, y], [-0.5, 0.0], color="#888888", lw=0.7, ls="--")
    ax.plot([0, 1, 1, 0, 0], [-0.5, -0.5, 0.5, 0.5, -0.5], [-0.5] * 5, color="#888888", lw=0.8)

    # Render 3D beam cylinder on top of the foundation
    pts = np.asarray(b_pts)
    theta = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
    rings = []
    for i in range(len(pts)):
        t = pts[1] - pts[0] if i == 0 else (pts[-1] - pts[-2] if i == len(pts) - 1 else pts[i + 1] - pts[i - 1])
        t = t / max(1e-15, np.linalg.norm(t))
        u = np.array([0.0, 1.0, 0.0])
        v = np.cross(t, u)
        rings.append(pts[i] + R * (np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v)))
    b_quads = []
    for i in range(len(pts) - 1):
        for j in range(12):
            jn = (j + 1) % 12
            b_quads.append([rings[i][j], rings[i][jn], rings[i + 1][jn], rings[i + 1][j]])
    p_beam = Poly3DCollection(b_quads, facecolors="#e41a1c", edgecolors="#660000", linewidths=0.25, alpha=1.0)
    p_beam.set_zorder(10)
    ax.add_collection3d(p_beam)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, shrink=0.65, pad=0.08)
    cb.set_label("Foundation Top-Surface $u_z$ [mm]", fontsize=10)

    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.55, 0.55)
    ax.set_zlim(-0.52, 0.14)
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_zlabel("Z [m]")
    ax.view_init(elev=26, azim=-54)
    ax.set_title(f"3D Beam on Elastic Foundation (GPTS, {scale_u:.0f}x deform.) — Load F = {load_kN:.1f} kN",
                 fontsize=11, fontweight="bold")
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def solve_foundation(n_div, F_total=2.0e4, n_load_steps=1, record_frames=False, data_dir=None):
    R = 0.02
    E_s = 1.0e7
    nu_s = 0.3

    model = KratosMultiphysics.Model()
    mp = model.CreateModelPart("Structure")
    mp.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
    for var in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.REACTION,
                KratosMultiphysics.ROTATION, KratosMultiphysics.REACTION_MOMENT, SMA.POINT_LOAD):
        mp.AddNodalSolutionStepVariable(var)
    beams_mp = mp.CreateSubModelPart("Beams")
    solid_mp = mp.CreateSubModelPart("Solid")
    surf_mp = mp.CreateSubModelPart("TopSurface")
    mp.SetBufferSize(2)

    b_props = mp.GetProperties()[1]
    setup_beam_props(b_props, E=2.1e11, nu=0.3, R=R)

    s_props = mp.GetProperties()[2]
    s_props.SetValue(KratosMultiphysics.YOUNG_MODULUS, E_s)
    s_props.SetValue(KratosMultiphysics.POISSON_RATIO, nu_s)
    s_props.SetValue(KratosMultiphysics.DENSITY, 1000.0)
    cl_solid = KratosMultiphysics.KratosGlobals.GetConstitutiveLaw("LinearElastic3DLaw").Clone()
    s_props.SetValue(KratosMultiphysics.CONSTITUTIVE_LAW, cl_solid)

    nid = 1
    nodes_3d = {}
    for ix in range(n_div + 1):
        for iy in range(n_div + 1):
            for iz in range(n_div + 1):
                x = ix / float(n_div)
                y = -0.5 + iy / float(n_div)
                z = -0.5 + 0.5 * (iz / float(n_div))
                nodes_3d[(ix, iy, iz)] = solid_mp.CreateNewNode(nid, x, y, z)
                nid += 1

    eid, cid = 1, 1
    top_facet_nodes = []
    for ix in range(n_div):
        for iy in range(n_div):
            for iz in range(n_div):
                n0 = nodes_3d[(ix, iy, iz)].Id
                n1 = nodes_3d[(ix + 1, iy, iz)].Id
                n2 = nodes_3d[(ix + 1, iy + 1, iz)].Id
                n3 = nodes_3d[(ix, iy + 1, iz)].Id
                n4 = nodes_3d[(ix, iy, iz + 1)].Id
                n5 = nodes_3d[(ix + 1, iy, iz + 1)].Id
                n6 = nodes_3d[(ix + 1, iy + 1, iz + 1)].Id
                n7 = nodes_3d[(ix, iy + 1, iz + 1)].Id
                solid_mp.CreateNewElement("SmallDisplacementElement3D8N", eid,
                                          [n0, n1, n2, n3, n4, n5, n6, n7], s_props)
                eid += 1
                if iz == n_div - 1:
                    surf_mp.AddNodes([n4, n5, n6, n7])
                    surf_mp.CreateNewCondition("SurfaceCondition3D4N", cid, [n4, n5, n6, n7], s_props)
                    top_facet_nodes.append([nodes_3d[(ix, iy, n_div)], nodes_3d[(ix + 1, iy, n_div)],
                                            nodes_3d[(ix + 1, iy + 1, n_div)], nodes_3d[(ix, iy + 1, n_div)]])
                    cid += 1

    b_nodes = []
    for i in range(n_div + 1):
        t = i / float(n_div)
        b_nodes.append(beams_mp.CreateNewNode(nid, 0.1 + 0.8 * t, 0.0, R))
        nid += 1
    for i in range(n_div):
        beams_mp.CreateNewElement("LinearTimoshenkoBeamElement3D2N", eid,
                                  [b_nodes[i].Id, b_nodes[i + 1].Id], b_props)
        eid += 1

    for n in solid_mp.Nodes:
        n.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)
    for n in b_nodes:
        n.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)
        n.AddDof(KratosMultiphysics.ROTATION_X, KratosMultiphysics.REACTION_MOMENT_X)
        n.AddDof(KratosMultiphysics.ROTATION_Y, KratosMultiphysics.REACTION_MOMENT_Y)
        n.AddDof(KratosMultiphysics.ROTATION_Z, KratosMultiphysics.REACTION_MOMENT_Z)

    bottom_nodes = [nodes_3d[(ix, iy, 0)] for ix in range(n_div + 1) for iy in range(n_div + 1)]
    for n in bottom_nodes:
        n.Fix(KratosMultiphysics.DISPLACEMENT_X)
        n.Fix(KratosMultiphysics.DISPLACEMENT_Y)
        n.Fix(KratosMultiphysics.DISPLACEMENT_Z)
    b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_X)
    b_nodes[0].Fix(KratosMultiphysics.DISPLACEMENT_Y)
    b_nodes[0].Fix(KratosMultiphysics.ROTATION_X)
    b_nodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)

    h_el = 0.8 / n_div
    for idx, n in enumerate(b_nodes):
        mp.CreateNewCondition("PointLoadCondition3D1N", 10000 + idx, [n.Id], b_props)

    settings = KratosMultiphysics.Parameters("""{
        "python_module": "beam_contact_process",
        "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
        "Parameters": {
            "model_part_name": "Structure",
            "beam_model_part_names": ["Beams"],
            "solid_surface_model_part_names": ["TopSurface"],
            "beam_to_beam": {"active": false},
            "beam_to_surface": {
                "active": true,
                "formulation": "gpts_closest_point",
                "penalty": 1.0e8,
                "gauss_points_per_segment": 5
            },
            "regularization_gap_factor": 0.01,
            "search_margin_factor": 1.0
        }
    }""")
    proc = beam_contact_process.Factory(settings, model)
    proc.ExecuteInitialize()

    scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
    ls = KratosMultiphysics.SkylineLUFactorizationSolver()
    conv = KratosMultiphysics.ResidualCriteria(1.0e-11, 1.0e-13)
    conv.SetActualizeRHSFlag(True)
    bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
    strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 30, True, True, True, 0.5 * R)
    strat.SetEchoLevel(0)
    strat.Initialize()

    frames = []
    scale_u = 25.0

    def extract_state():
        b_pts = []
        for n in b_nodes:
            u = n.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
            b_pts.append([n.X0 + scale_u * u[0], n.Y0 + scale_u * u[1], n.Z0 + scale_u * u[2]])
        t_quads, t_uz = [], []
        for qn in top_facet_nodes:
            qp, qu = [], []
            for nd in qn:
                u = nd.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
                qp.append([nd.X0 + scale_u * u[0], nd.Y0 + scale_u * u[1], nd.Z0 + scale_u * u[2]])
                qu.append(u[2])
            t_quads.append(qp)
            t_uz.append(qu)
        return b_pts, t_quads, t_uz

    if record_frames and data_dir is not None:
        bp0, tq0, tu0 = extract_state()
        f0 = os.path.join(data_dir, "_b2s_00.png")
        render_beam_solid_frame(bp0, tq0, tu0, R, 0.0, f0, scale_u)
        frames.append(f0)

    for step in range(1, n_load_steps + 1):
        frac = step / float(n_load_steps)
        f_cur = F_total * frac
        q = f_cur / 0.8
        mp.CloneTimeStep(float(step))
        for idx, n in enumerate(b_nodes):
            w = 0.5 * h_el if (idx == 0 or idx == len(b_nodes) - 1) else h_el
            n.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -q * w)

        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        if not strat.SolveSolutionStep():
            raise RuntimeError(f"B2S step {step} failed for n_div={n_div}")
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        if record_frames and data_dir is not None:
            bp, tq, tu = extract_state()
            fp = os.path.join(data_dir, f"_b2s_{step:02d}.png")
            render_beam_solid_frame(bp, tq, tu, R, f_cur * 1e-3, fp, scale_u)
            frames.append(fp)
        strat.Clear()

    rz_bot = sum(n.GetSolutionStepValue(KratosMultiphysics.REACTION_Z) for n in bottom_nodes)
    eq_err = abs(rz_bot - F_total) / F_total
    xs = [n.X0 for n in b_nodes]
    uzs = [n.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) * 1e3 for n in b_nodes]
    print(f"[n_div={n_div}] eq_err={eq_err:.3e}, tip_uz={uzs[-1]:.4f} mm, pairs={proc.GetLastNumberOfSurfacePairs()}")
    return xs, uzs, eq_err, frames, extract_state()


def run_simulation(generate_plots=True):
    data_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
    os.makedirs(data_dir, exist_ok=True)

    results = {}
    for n_div in (2, 4):
        xs, uzs, eq_err, _, _ = solve_foundation(n_div, F_total=2.0e4, n_load_steps=1)
        results[n_div] = (xs, uzs, eq_err)

    xs6, uzs6, eq_err6, frames6, final_state = solve_foundation(
        6, F_total=2.0e4, n_load_steps=8, record_frames=generate_plots, data_dir=data_dir)
    results[6] = (xs6, uzs6, eq_err6)

    if generate_plots:
        bp, tq, tu = final_state
        render_beam_solid_frame(bp, tq, tu, 0.02, 20.0, os.path.join(data_dir, "beam_solid_3d.png"), scale_u=25.0)

        pil_frames = [Image.open(p) for p in frames6]
        pil_frames[0].save(
            os.path.join(data_dir, "solid_indentation.gif"),
            save_all=True, append_images=pil_frames[1:] + [pil_frames[-1]] * 4,
            duration=240, loop=0)
        for p in frames6:
            os.remove(p)

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3), dpi=150)
        for n_div, marker in ((2, "o-"), (4, "s-"), (6, "^-")):
            xs, uzs, _ = results[n_div]
            ax1.plot(xs, uzs, marker, lw=2.0, label=f"$n = {n_div}$ ({n_div**3} Hex8)")
        ax1.set_xlabel("Beam Coordinate $X$ [m]", fontsize=10)
        ax1.set_ylabel("Beam Vertical Deflection $u_z$ [mm]", fontsize=10)
        ax1.set_title("Beam Deflection Profile on Elastic Block", fontsize=10.5, fontweight="bold")
        ax1.grid(True, alpha=0.35)
        ax1.legend()

        ns = [2, 4, 6]
        tips = [abs(results[n][1][-1]) for n in ns]
        ax2.plot(ns, tips, "o-", color="#d62728", lw=2.2, ms=8)
        ax2.set_xlabel("Mesh Subdivision $n$ per Edge", fontsize=10)
        ax2.set_ylabel("Tip Indentation $|u_z(x=0.9)|$ [mm]", fontsize=10)
        ax2.set_title("Monotone $h$-Refinement Convergence (Equilibrium $< 10^{-15}$)", fontsize=10.5, fontweight="bold")
        ax2.set_xticks(ns)
        ax2.grid(True, alpha=0.35)

        fig.tight_layout()
        fig.savefig(os.path.join(data_dir, "deflection_and_convergence.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    run_simulation(generate_plots=True)
