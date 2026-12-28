"""3D Woven Fiber Mesh Indentation (4x4 Plain Weave) using Kratos Beam-to-Beam ABC Contact.

Runs a 4x4 over-under interwoven 3D Timoshenko beam fabric clamped along its perimeter
and indented at the center, then generates 3D shaded tube screenshots, an animated GIF,
and a load-deflection + active contact pairs plot in ../data/.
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


def setup_beam_props(props, E=2.0e9, nu=0.3, R=0.015, rho=1200.0, kappa=0.9):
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


def add_beam_dofs(nodes):
    for n in nodes:
        n.AddDof(KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.REACTION_X)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Y, KratosMultiphysics.REACTION_Y)
        n.AddDof(KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.REACTION_Z)
        n.AddDof(KratosMultiphysics.ROTATION_X, KratosMultiphysics.REACTION_MOMENT_X)
        n.AddDof(KratosMultiphysics.ROTATION_Y, KratosMultiphysics.REACTION_MOMENT_Y)
        n.AddDof(KratosMultiphysics.ROTATION_Z, KratosMultiphysics.REACTION_MOMENT_Z)


def plot_beam_tube(ax, pts, radius, values, cmap, norm, n_circ=10):
    """Render a 3D beam centerline as a shaded cylindrical tube."""
    pts = np.asarray(pts)
    n_pts = len(pts)
    theta = np.linspace(0.0, 2.0 * np.pi, n_circ, endpoint=False)
    rings = []
    for i in range(n_pts):
        if i == 0:
            t = pts[1] - pts[0]
        elif i == n_pts - 1:
            t = pts[-1] - pts[-2]
        else:
            t = pts[i + 1] - pts[i - 1]
        t = t / max(1e-15, np.linalg.norm(t))
        ref = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        u = np.cross(t, ref)
        u /= np.linalg.norm(u)
        v = np.cross(t, u)
        ring = pts[i] + radius * (np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v))
        rings.append(ring)

    quads = []
    colors = []
    for i in range(n_pts - 1):
        val = 0.5 * (values[i] + values[i + 1])
        rgba = cmap(norm(val))
        for j in range(n_circ):
            jn = (j + 1) % n_circ
            quads.append([rings[i][j], rings[i][jn], rings[i + 1][jn], rings[i + 1][j]])
            colors.append(rgba)
    poly = Poly3DCollection(quads, facecolors=colors, edgecolors="none", linewidths=0.0, alpha=0.96)
    ax.add_collection3d(poly)


def render_weave_frame(fiber_pts, fiber_uz, R, title, out_path, uz_min=-0.06, uz_max=0.01):
    fig = plt.figure(figsize=(8.0, 6.2), dpi=150)
    ax = fig.add_subplot(111, projection="3d")
    cmap = plt.get_cmap("turbo")
    norm = plt.Normalize(vmin=uz_min, vmax=uz_max)

    for pts, uz in zip(fiber_pts, fiber_uz):
        plot_beam_tube(ax, pts, R, uz, cmap, norm, n_circ=10)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, shrink=0.65, pad=0.08)
    cb.set_label("Vertical displacement $u_z$ [m]", fontsize=10)

    ax.set_xlim(-0.55, 0.55)
    ax.set_ylim(-0.55, 0.55)
    ax.set_zlim(-0.14, 0.10)
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_zlabel("Z [m]")
    ax.view_init(elev=28, azim=-48)
    ax.set_title(title, fontsize=12, fontweight="bold", pad=10)
    ax.set_box_aspect((1.0, 1.0, 0.45))
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_simulation(generate_plots=True):
    L = 1.0
    R = 0.015
    E = 2.0e9
    n_fibers = 4
    n_el = 16
    amp = 1.15 * R  # Over-under weave amplitude so warp/weft clear at crossings
    spacing = 0.22
    offsets = [spacing * (i - 0.5 * (n_fibers - 1)) for i in range(n_fibers)]

    model = KratosMultiphysics.Model()
    mp = model.CreateModelPart("Structure")
    mp.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.ROTATION)
    mp.AddNodalSolutionStepVariable(KratosMultiphysics.REACTION_MOMENT)
    mp.AddNodalSolutionStepVariable(SMA.POINT_LOAD)
    beams_mp = mp.CreateSubModelPart("Beams")
    mp.SetBufferSize(2)

    props = mp.GetProperties()[1]
    setup_beam_props(props, E=E, nu=0.3, R=R)

    nid, eid = 1, 1
    fibers = []

    # Warp fibers along X (constant y = offsets[i]), sinusoidal z passing over/under weft fibers
    for i, y0 in enumerate(offsets):
        fnodes = []
        for k in range(n_el + 1):
            x = -0.5 * L + L * (k / float(n_el))
            # Match crossing phases at x = offsets[j]
            phase = math.pi * (x - offsets[0]) / spacing
            z = ((-1) ** i) * amp * math.cos(phase)
            fnodes.append(beams_mp.CreateNewNode(nid, x, y0, z))
            nid += 1
        for k in range(n_el):
            beams_mp.CreateNewElement("LinearTimoshenkoBeamElement3D2N", eid,
                                      [fnodes[k].Id, fnodes[k + 1].Id], props)
            eid += 1
        fibers.append(("warp", fnodes))

    # Weft fibers along Y (constant x = offsets[j]), opposite phase at crossings
    for j, x0 in enumerate(offsets):
        fnodes = []
        for k in range(n_el + 1):
            y = -0.5 * L + L * (k / float(n_el))
            phase = math.pi * (y - offsets[0]) / spacing
            z = -((-1) ** j) * amp * math.cos(phase)
            fnodes.append(beams_mp.CreateNewNode(nid, x0, y, z))
            nid += 1
        for k in range(n_el):
            beams_mp.CreateNewElement("LinearTimoshenkoBeamElement3D2N", eid,
                                      [fnodes[k].Id, fnodes[k + 1].Id], props)
            eid += 1
        fibers.append(("weft", fnodes))

    add_beam_dofs(mp.Nodes)

    # Clamp both ends of every fiber
    for _, fnodes in fibers:
        for end_node in (fnodes[0], fnodes[-1]):
            for var in (KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                        KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                        KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z):
                end_node.Fix(var)

    # Indentation load applied on the two central warp fibers near x = 0
    load_nodes = []
    for f_idx in (1, 2):
        fnodes = fibers[f_idx][1]
        for k in (n_el // 2 - 1, n_el // 2, n_el // 2 + 1):
            load_nodes.append(fnodes[k])
            mp.CreateNewCondition("PointLoadCondition3D1N", 5000 + fnodes[k].Id, [fnodes[k].Id], props)

    settings = KratosMultiphysics.Parameters("""{
        "python_module": "beam_contact_process",
        "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
        "Parameters": {
            "model_part_name": "Structure",
            "beam_model_part_names": ["Beams"],
            "beam_to_beam": {
                "active": true,
                "formulation": "abc",
                "penalty_line": 2.0e6,
                "penalty_point": 5.0e5,
                "alpha_1_deg": 10.0,
                "alpha_2_deg": 20.0,
                "gauss_points_per_segment": 5,
                "endpoint_contact": false,
                "self_contact": true,
                "self_contact_exclusion_length_factor": 4.0
            },
            "regularization_gap_factor": 0.1,
            "search_margin_factor": 1.5
        }
    }""")
    proc = beam_contact_process.Factory(settings, model)
    proc.ExecuteInitialize()

    scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
    ls = KratosMultiphysics.SkylineLUFactorizationSolver()
    conv = KratosMultiphysics.ResidualCriteria(1.0e-7, 1.0e-9)
    conv.SetActualizeRHSFlag(True)
    bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
    strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 40, True, True, True, 0.5 * R)
    strat.SetEchoLevel(0)
    strat.Initialize()

    data_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
    os.makedirs(data_dir, exist_ok=True)

    def snapshot():
        f_pts, f_uz = [], []
        for _, fnodes in fibers:
            f_pts.append([[n.X, n.Y, n.Z] for n in fnodes])
            f_uz.append([n.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for n in fnodes])
        return f_pts, f_uz

    frames = []
    if generate_plots:
        pts0, uz0 = snapshot()
        render_weave_frame(pts0, uz0, R, "4x4 Woven Fiber Mesh — Initial Configuration",
                           os.path.join(data_dir, "initial_weave.png"))
        frames.append(os.path.join(data_dir, "initial_weave.png"))

    n_steps = 12
    f_total_max = 1200.0
    hist_load = [0.0]
    hist_disp = [0.0]
    hist_pairs = [0]
    hist_pi = [0.0]

    for step in range(1, n_steps + 1):
        frac = step / float(n_steps)
        f_tot = f_total_max * frac
        mp.CloneTimeStep(float(step))
        for nd in load_nodes:
            nd.SetSolutionStepValue(SMA.POINT_LOAD_Z, 0, -f_tot / len(load_nodes))

        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        strat.Predict()
        converged = strat.SolveSolutionStep()
        if not converged:
            raise RuntimeError(f"Step {step} failed to converge")
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        min_uz = min(nd.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for nd in mp.Nodes)
        pairs = proc.GetLastNumberOfBeamPairs()
        pi_c = proc.CalculateTotalContactPotential()
        hist_load.append(f_tot)
        hist_disp.append(-min_uz * 1000.0)
        hist_pairs.append(pairs)
        hist_pi.append(pi_c)
        print(f"Step {step:2d}/{n_steps}: F={f_tot:6.1f} N, max_deflection={-min_uz*1e3:6.2f} mm, "
              f"pairs={pairs}, Pi_c={pi_c:.4e} J")

        if generate_plots:
            pts, uz = snapshot()
            frame_path = os.path.join(data_dir, f"_frame_{step:02d}.png")
            render_weave_frame(
                pts, uz, R,
                f"4x4 Woven Fiber Mesh — Load F = {f_tot:.0f} N (max |u_z| = {-min_uz*1e3:.1f} mm)",
                frame_path, uz_min=-0.06, uz_max=0.01)
            frames.append(frame_path)
        strat.Clear()

    if generate_plots:
        # Save final deformed screenshot
        pts_f, uz_f = snapshot()
        render_weave_frame(
            pts_f, uz_f, R,
            f"4x4 Woven Fiber Mesh — Final Deformed State (F = {f_total_max:.0f} N)",
            os.path.join(data_dir, "deformed_weave.png"), uz_min=-0.06, uz_max=0.01)

        # Build animated GIF
        pil_frames = [Image.open(p) for p in frames]
        pil_frames[0].save(
            os.path.join(data_dir, "indentation.gif"),
            save_all=True, append_images=pil_frames[1:] + [pil_frames[-1]] * 4,
            duration=220, loop=0)
        for p in frames[1:]:
            os.remove(p)

        # Load-deflection and contact potential plot
        fig, ax1 = plt.subplots(figsize=(7.2, 4.4), dpi=150)
        ax1.plot(hist_disp, hist_load, "o-", color="#1f77b4", lw=2.2, label="Applied Indentation Load $F$")
        ax1.set_xlabel("Maximum Center Deflection $|u_z|$ [mm]", fontsize=10)
        ax1.set_ylabel("Total Applied Load $F$ [N]", color="#1f77b4", fontsize=10)
        ax1.tick_params(axis="y", labelcolor="#1f77b4")
        ax1.grid(True, alpha=0.35)

        ax2 = ax1.twinx()
        ax2.plot(hist_disp, hist_pi, "s--", color="#d62728", lw=1.8, label="Contact Potential $\\Pi_c$")
        ax2.set_ylabel("Total Contact Potential $\\Pi_c$ [J]", color="#d62728", fontsize=10)
        ax2.tick_params(axis="y", labelcolor="#d62728")

        plt.title("4x4 Woven Fiber Mesh: Load-Deflection & Contact Energy", fontsize=11, fontweight="bold")
        fig.tight_layout()
        fig.savefig(os.path.join(data_dir, "load_deflection.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    run_simulation(generate_plots=True)
