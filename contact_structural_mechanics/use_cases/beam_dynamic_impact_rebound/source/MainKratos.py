"""Dynamic 3D Beam-on-Beam Impact & Rebound (Newmark-Bossak Implicit Dynamics).

Simulates a free 3D Timoshenko beam flying downward at v_z = -0.5 m/s onto a clamped
crossing beam at 45 deg (point_only) and 15 deg (energy-conserving potential-based ABC).
Generates 3D shaded tube impact/rebound frames, an animated GIF, and energy-partition plots.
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


def setup_beam_props(props, E=1.0e9, nu=0.3, R=0.01, rho=1000.0, kappa=0.9):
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


def plot_beam_tube(ax, pts, radius, color, n_circ=12):
    pts = np.asarray(pts)
    n_pts = len(pts)
    theta = np.linspace(0.0, 2.0 * np.pi, n_circ, endpoint=False)
    rings = []
    for i in range(n_pts):
        t = pts[1] - pts[0] if i == 0 else (pts[-1] - pts[-2] if i == n_pts - 1 else pts[i + 1] - pts[i - 1])
        t = t / max(1e-15, np.linalg.norm(t))
        ref = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        u = np.cross(t, ref)
        u /= np.linalg.norm(u)
        v = np.cross(t, u)
        rings.append(pts[i] + radius * (np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v)))

    quads = []
    for i in range(n_pts - 1):
        for j in range(n_circ):
            jn = (j + 1) % n_circ
            quads.append([rings[i][j], rings[i][jn], rings[i + 1][jn], rings[i + 1][j]])
    ax.add_collection3d(Poly3DCollection(quads, facecolors=color, edgecolors="k", linewidths=0.15, alpha=0.92))


def render_impact_frame(b1_pts, b2_pts, R, time_ms, pi_con, out_path):
    fig = plt.figure(figsize=(7.6, 5.4), dpi=150)
    ax = fig.add_subplot(111, projection="3d")
    plot_beam_tube(ax, b1_pts, R, "#1f77b4")
    plot_beam_tube(ax, b2_pts, R, "#ff7f0e")

    ax.set_xlim(-0.22, 0.22)
    ax.set_ylim(-0.22, 0.22)
    ax.set_zlim(-0.04, 0.06)
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_zlabel("Z [m]")
    ax.view_init(elev=24, azim=-52)
    ax.set_box_aspect((1.0, 1.0, 0.45))
    ax.set_title(f"45° Dynamic Beam Impact — t = {time_ms:.2f} ms | $\\Pi_c$ = {pi_con*1e3:.2f} mJ",
                 fontsize=11, fontweight="bold")
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_case(formulation, angle_deg, n_el=5, n_steps=120, dt=5.0e-5, record_frames=False, data_dir=None):
    R = 0.01
    L = 0.4
    E = 1.0e9
    rho = 1000.0

    model = KratosMultiphysics.Model()
    mp = model.CreateModelPart("Structure")
    mp.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
    for var in (KratosMultiphysics.DISPLACEMENT, KratosMultiphysics.REACTION,
                KratosMultiphysics.ROTATION, KratosMultiphysics.REACTION_MOMENT,
                KratosMultiphysics.VELOCITY, KratosMultiphysics.ACCELERATION,
                KratosMultiphysics.ANGULAR_VELOCITY, KratosMultiphysics.ANGULAR_ACCELERATION):
        mp.AddNodalSolutionStepVariable(var)
    beams_mp = mp.CreateSubModelPart("Beams")
    mp.SetBufferSize(2)

    props = mp.GetProperties()[1]
    setup_beam_props(props, E=E, nu=0.3, R=R, rho=rho)

    ang = math.radians(angle_deg)
    nid, eid = 1, 1

    def make_beam(p0, p1):
        nonlocal nid, eid
        nodes = []
        for i in range(n_el + 1):
            t = i / float(n_el)
            nodes.append(beams_mp.CreateNewNode(
                nid, p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1]), p0[2] + t * (p1[2] - p0[2])))
            nid += 1
        for i in range(n_el):
            beams_mp.CreateNewElement("NonLinearTimoshenkoBeamElement3D2N", eid,
                                      [nodes[i].Id, nodes[i + 1].Id], props)
            eid += 1
        return nodes

    b1_nodes = make_beam((-0.5 * L, 0.0, 2.0 * R + 0.0015), (0.5 * L, 0.0, 2.0 * R + 0.0015))
    b2_nodes = make_beam((-0.5 * L * math.cos(ang), -0.5 * L * math.sin(ang), 0.0),
                         (0.5 * L * math.cos(ang), 0.5 * L * math.sin(ang), 0.0))
    add_beam_dofs(mp.Nodes)

    for n in (b2_nodes[0], b2_nodes[-1]):
        for var in (KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                    KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                    KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z):
            n.Fix(var)
    for n in b1_nodes:
        n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 0, -0.5)
        n.SetSolutionStepValue(KratosMultiphysics.VELOCITY_Z, 1, -0.5)

    settings = KratosMultiphysics.Parameters(f"""{{
        "python_module": "beam_contact_process",
        "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
        "Parameters": {{
            "model_part_name": "Structure",
            "beam_model_part_names": ["Beams"],
            "beam_to_beam": {{
                "active": true,
                "formulation": "{formulation}",
                "penalty_line": 5.0e5,
                "penalty_point": 5.0e4,
                "endpoint_contact": false,
                "self_contact": false
            }},
            "regularization_gap_factor": 0.1,
            "search_margin_factor": 2.0
        }}
    }}""")
    proc = beam_contact_process.Factory(settings, model)
    proc.ExecuteInitialize()

    scheme = SMA.StructuralMechanicsBossakScheme(KratosMultiphysics.Parameters('{"damp_factor_m": 0.0}'))
    ls = KratosMultiphysics.SkylineLUFactorizationSolver()
    conv = KratosMultiphysics.ResidualCriteria(1.0e-7, 1.0e-9)
    bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
    strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 50, False, True, True, 0.5 * R)
    strat.SetEchoLevel(0)
    strat.Initialize()

    def compute_energies():
        e_kin, e_int = 0.0, 0.0
        pi = mp.ProcessInfo
        for elem in beams_mp.Elements:
            M = KratosMultiphysics.Matrix()
            elem.CalculateMassMatrix(M, pi)
            K = KratosMultiphysics.Matrix()
            rhs = KratosMultiphysics.Vector()
            elem.CalculateLocalSystem(K, rhs, pi)
            v_list, u_list = [], []
            for nd in elem.GetNodes():
                v = nd.GetSolutionStepValue(KratosMultiphysics.VELOCITY)
                av = nd.GetSolutionStepValue(KratosMultiphysics.ANGULAR_VELOCITY)
                u = nd.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
                rot = nd.GetSolutionStepValue(KratosMultiphysics.ROTATION)
                v_list.extend([v[0], v[1], v[2], av[0], av[1], av[2]])
                u_list.extend([u[0], u[1], u[2], rot[0], rot[1], rot[2]])
            mv = M * KratosMultiphysics.Vector(v_list)
            e_kin += 0.5 * sum(v_list[i] * mv[i] for i in range(12))
            e_int += 0.5 * max(0.0, sum(-u_list[i] * rhs[i] for i in range(12)))
        e_con = proc.CalculateTotalContactPotential()
        return e_kin, e_int, e_con

    ek0, ei0, ec0 = compute_energies()
    e0 = ek0 + ei0 + ec0
    times = [0.0]
    hist = {"kin": [ek0], "int": [ei0], "con": [ec0], "tot": [e0]}
    frames = []
    key_snapshots = {}

    if record_frames and data_dir is not None:
        b1p = [[n.X, n.Y, n.Z] for n in b1_nodes]
        b2p = [[n.X, n.Y, n.Z] for n in b2_nodes]
        fp0 = os.path.join(data_dir, "_dyn_000.png")
        render_impact_frame(b1p, b2p, R, 0.0, 0.0, fp0)
        frames.append(fp0)
        key_snapshots[0] = (b1p, b2p, 0.0, 0.0)

    for step in range(1, n_steps + 1):
        t_cur = step * dt
        mp.CloneTimeStep(t_cur)
        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        strat.Predict()
        if not strat.SolveSolutionStep():
            raise RuntimeError(f"Dynamic step {step} failed for {formulation}")
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()
        ek, ei, ec = compute_energies()
        times.append(t_cur * 1e3)
        hist["kin"].append(ek)
        hist["int"].append(ei)
        hist["con"].append(ec)
        hist["tot"].append(ek + ei + ec)

        if record_frames and data_dir is not None and (step % 6 == 0 or step in (40, 80, n_steps)):
            b1p = [[n.X, n.Y, n.Z] for n in b1_nodes]
            b2p = [[n.X, n.Y, n.Z] for n in b2_nodes]
            if step % 6 == 0:
                fp = os.path.join(data_dir, f"_dyn_{step:03d}.png")
                render_impact_frame(b1p, b2p, R, t_cur * 1e3, ec, fp)
                frames.append(fp)
            if step in (40, 80, n_steps):
                key_snapshots[step] = (b1p, b2p, t_cur * 1e3, ec)
        strat.Clear()

    max_drift = max(abs(e - e0) / e0 for e in hist["tot"])
    print(f"[{formulation} {angle_deg:.0f} deg] E0={e0:.6e} J, max_Pi_con={max(hist['con']):.6e} J, "
          f"max_drift={100.0*max_drift:.4f}%")
    return times, hist, frames, key_snapshots


def run_simulation(generate_plots=True):
    data_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
    os.makedirs(data_dir, exist_ok=True)

    t45, h45, frames45, snaps45 = run_case(
        "point_only", 45.0, n_el=5, n_steps=120, dt=5.0e-5, record_frames=generate_plots, data_dir=data_dir)
    t15, h15, _, _ = run_case(
        "abc_potential", 15.0, n_el=1, n_steps=80, dt=5.0e-5, record_frames=False)

    if generate_plots:
        # 1. Animated GIF
        pil_frames = [Image.open(p) for p in frames45]
        pil_frames[0].save(
            os.path.join(data_dir, "impact_rebound.gif"),
            save_all=True, append_images=pil_frames[1:] + [pil_frames[-1]] * 4,
            duration=140, loop=0)
        for p in frames45:
            os.remove(p)

        # 2. 3-panel impact sequence screenshot
        fig = plt.figure(figsize=(12.5, 4.2), dpi=150)
        for idx, step in enumerate((0, 40, 120)):
            b1p, b2p, tms, ec = snaps45[step]
            ax = fig.add_subplot(1, 3, idx + 1, projection="3d")
            plot_beam_tube(ax, b1p, 0.01, "#1f77b4")
            plot_beam_tube(ax, b2p, 0.01, "#ff7f0e")
            ax.set_xlim(-0.22, 0.22)
            ax.set_ylim(-0.22, 0.22)
            ax.set_zlim(-0.04, 0.06)
            ax.view_init(elev=22, azim=-50)
            ax.set_box_aspect((1.0, 1.0, 0.45))
            labels = ["Approach", "Peak Impact", "Elastic Rebound"]
            ax.set_title(f"{labels[idx]} (t = {tms:.1f} ms)\n$\\Pi_c$ = {ec*1e3:.2f} mJ", fontsize=10, fontweight="bold")
        plt.tight_layout()
        fig.savefig(os.path.join(data_dir, "impact_sequence.png"), dpi=150)
        plt.close(fig)

        # 3. Energy conservation & partition plot (45 deg point_only + 15 deg abc_potential)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)
        for ax, ts, hh, title in (
            (ax1, t45, h45, "45° Crossing (`point_only`, Newmark $\\gamma=0.5, \\beta=0.25$)"),
            (ax2, t15, h15, "15° Shallow Crossing (`abc_potential`, inside $[\\alpha_1, \\alpha_2]$)"),
        ):
            ax.plot(ts, np.array(hh["kin"]) * 1e3, lw=2.0, label="Kinetic $E_{\\mathrm{kin}}$")
            ax.plot(ts, np.array(hh["int"]) * 1e3, lw=2.0, label="Strain $E_{\\mathrm{int}}$")
            ax.plot(ts, np.array(hh["con"]) * 1e3, lw=2.0, label="Contact $\\Pi_c$")
            ax.plot(ts, np.array(hh["tot"]) * 1e3, "k--", lw=2.2, label="Total $E_{\\mathrm{tot}}$")
            ax.set_xlabel("Time [ms]", fontsize=10)
            ax.set_ylabel("Energy [mJ]", fontsize=10)
            ax.set_title(title, fontsize=10, fontweight="bold")
            ax.grid(True, alpha=0.35)
            ax.legend(fontsize=8.5, loc="best")
        fig.tight_layout()
        fig.savefig(os.path.join(data_dir, "energy_history.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    run_simulation(generate_plots=True)
