"""7-Fiber Braided Wire Rope Under Axial Tension and Twisting (Meier et al. 2017 setup).

Models 1 central core fiber + 6 surrounding ring fibers (l = 5 m, R = 0.01 m, E = 1e9 Pa)
with NonLinearTimoshenkoBeamElement3D2N, ABC beam-to-beam self-contact, and increment-capped
Newton-Raphson (BeamContactNewtonRaphsonStrategy). Generates 3D screenshots, GIF, and torque plot.
"""

import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.ContactStructuralMechanicsApplication import beam_contact_process


def setup_beam_props(props, E=1.0e9, nu=0.3, R=0.01, rho=7850.0, kappa=0.9):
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


def render_rope_frame(fiber_coords, theta_deg, torque, out_path):
    """Render 3D helical rope (radially magnified for visual clarity) + end cross-section."""
    fig = plt.figure(figsize=(10.0, 4.6), dpi=150)
    ax3d = fig.add_subplot(121, projection="3d")
    ax2d = fig.add_subplot(122)

    colors = ["#222222", "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628"]
    for idx, pts in enumerate(fiber_coords):
        pts = np.asarray(pts)
        lw = 4.2 if idx == 0 else 3.6
        # Plot y, z in mm and x in m so helical braid is clearly visible
        ax3d.plot(pts[:, 0], pts[:, 1] * 1e3, pts[:, 2] * 1e3,
                  color=colors[idx], lw=lw, solid_capstyle="round",
                  label="Core" if idx == 0 else (f"Ring {idx}" if idx <= 2 else None))
        # Mid-span & tip cross-section circles
        mid = pts[len(pts) // 2]
        tip = pts[-1]
        c_mid = plt.Circle((mid[1] * 1e3, mid[2] * 1e3), 10.0, color=colors[idx], alpha=0.25, ec=colors[idx], lw=1.2)
        c_tip = plt.Circle((tip[1] * 1e3, tip[2] * 1e3), 10.0, color=colors[idx], alpha=0.75, ec="k", lw=1.2)
        ax2d.add_patch(c_mid)
        ax2d.add_patch(c_tip)

    ax3d.set_xlim(0.0, 5.05)
    ax3d.set_ylim(-35, 35)
    ax3d.set_zlim(-35, 35)
    ax3d.set_xlabel("Axial $X$ [m]")
    ax3d.set_ylabel("$Y$ [mm]")
    ax3d.set_zlabel("$Z$ [mm]")
    ax3d.view_init(elev=18, azim=-55)
    ax3d.set_title(f"7-Fiber Rope — Twist $\\theta = {theta_deg:.1f}^\\circ$", fontsize=11, fontweight="bold")

    ax2d.set_xlim(-38, 38)
    ax2d.set_ylim(-38, 38)
    ax2d.set_aspect("equal")
    ax2d.grid(True, alpha=0.35)
    ax2d.set_xlabel("$Y$ [mm]")
    ax2d.set_ylabel("$Z$ [mm]")
    ax2d.set_title(f"Cross-Section (mid: translucent, tip: solid)\nTorque $T_x = {torque:.2f}$ N·m", fontsize=10, fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_simulation(generate_plots=True):
    l = 5.0
    R = 0.01
    E = 1.0e9
    n_el = 10
    inc_cap = 0.005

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

    centers = [(0.0, 0.0)]
    r_ring = 2.15 * R
    for k in range(6):
        th = k * (math.pi / 3.0)
        centers.append((r_ring * math.cos(th), r_ring * math.sin(th)))

    nid, eid = 1, 1
    fibers = []
    for cy, cz in centers:
        fnodes = []
        for i in range(n_el + 1):
            x = l * (i / float(n_el))
            fnodes.append(beams_mp.CreateNewNode(nid, x, cy, cz))
            nid += 1
        for i in range(n_el):
            beams_mp.CreateNewElement("NonLinearTimoshenkoBeamElement3D2N", eid,
                                      [fnodes[i].Id, fnodes[i + 1].Id], props)
            eid += 1
        fibers.append((cy, cz, fnodes))
    add_beam_dofs(mp.Nodes)

    for cy, cz, fnodes in fibers:
        for var in (KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                    KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                    KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z):
            fnodes[0].Fix(var)
        fnodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Y)
        fnodes[-1].Fix(KratosMultiphysics.DISPLACEMENT_Z)
        fnodes[-1].Fix(KratosMultiphysics.ROTATION_X)
        fnodes[-1].SetSolutionStepValue(SMA.POINT_LOAD_X, 0, 1000.0 / len(fibers))
        mp.CreateNewCondition("PointLoadCondition3D1N", 5000 + fnodes[-1].Id, [fnodes[-1].Id], props)

    settings = KratosMultiphysics.Parameters("""{
        "python_module": "beam_contact_process",
        "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
        "Parameters": {
            "model_part_name": "Structure",
            "beam_model_part_names": ["Beams"],
            "beam_to_beam": {
                "active": true,
                "formulation": "abc",
                "penalty_line": 1.0e5,
                "penalty_point": 1.0e4,
                "endpoint_contact": false,
                "self_contact": true
            },
            "regularization_gap_factor": 0.1,
            "search_margin_factor": 1.5
        }
    }""")
    proc = beam_contact_process.Factory(settings, model)
    proc.ExecuteInitialize()

    scheme = KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()
    ls = KratosMultiphysics.SkylineLUFactorizationSolver()
    conv = KratosMultiphysics.ResidualCriteria(1.0e-6, 1.0e-8)
    conv.SetActualizeRHSFlag(True)
    bs = KratosMultiphysics.ResidualBasedBlockBuilderAndSolver(ls)
    strat = CSMA.BeamContactNewtonRaphsonStrategy(mp, scheme, conv, bs, 50, True, True, True, inc_cap)
    strat.SetEchoLevel(0)
    strat.Initialize()

    data_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
    os.makedirs(data_dir, exist_ok=True)

    # Step 0: axial pre-tension
    mp.CloneTimeStep(0.5)
    proc.ExecuteInitializeSolutionStep()
    strat.InitializeSolutionStep()
    strat.Predict()
    if not strat.SolveSolutionStep():
        raise RuntimeError("Pre-tension step failed")
    strat.FinalizeSolutionStep()
    proc.ExecuteFinalizeSolutionStep()
    strat.Clear()

    def get_coords():
        return [[[n.X, n.Y, n.Z] for n in fnodes] for _, _, fnodes in fibers]

    frames = []
    if generate_plots:
        p0 = os.path.join(data_dir, "rope_initial.png")
        render_rope_frame(get_coords(), 0.0, 0.0, p0)
        frames.append(p0)

    n_steps = 11
    dtheta = 0.05
    angles_deg = [0.0]
    torques = [0.0]
    pis = [0.0]

    for step in range(1, n_steps + 1):
        theta = dtheta * step
        mp.CloneTimeStep(float(step))
        ct, st = math.cos(theta), math.sin(theta)
        for cy, cz, fnodes in fibers:
            ty = ct * cy - st * cz
            tz = st * cy + ct * cz
            fnodes[-1].SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y, 0, ty - cy)
            fnodes[-1].SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z, 0, tz - cz)
            fnodes[-1].SetSolutionStepValue(KratosMultiphysics.ROTATION_X, 0, theta)

        proc.ExecuteInitializeSolutionStep()
        strat.InitializeSolutionStep()
        strat.Predict()
        if not strat.SolveSolutionStep():
            raise RuntimeError(f"Twist step {step} failed")
        strat.FinalizeSolutionStep()
        proc.ExecuteFinalizeSolutionStep()

        tx = 0.0
        for _, _, fnodes in fibers:
            nt = fnodes[-1]
            ry = nt.GetSolutionStepValue(KratosMultiphysics.REACTION_Y)
            rz = nt.GetSolutionStepValue(KratosMultiphysics.REACTION_Z)
            mx = nt.GetSolutionStepValue(KratosMultiphysics.REACTION_MOMENT_X)
            tx += (nt.Y * rz - nt.Z * ry) + mx

        pi_c = proc.CalculateTotalContactPotential()
        angles_deg.append(math.degrees(theta))
        torques.append(tx)
        pis.append(pi_c)
        print(f"Step {step:2d}/{n_steps}: theta={math.degrees(theta):5.1f} deg, T_x={tx:6.3f} N*m, "
              f"pairs={proc.GetLastNumberOfBeamPairs()}, Pi_c={pi_c:.3e} J")

        if generate_plots:
            fp = os.path.join(data_dir, f"_frame_{step:02d}.png")
            render_rope_frame(get_coords(), math.degrees(theta), tx, fp)
            frames.append(fp)
        strat.Clear()

    if generate_plots:
        render_rope_frame(get_coords(), angles_deg[-1], torques[-1],
                          os.path.join(data_dir, "rope_twisted.png"))
        pil_frames = [Image.open(p) for p in frames]
        pil_frames[0].save(
            os.path.join(data_dir, "rope_twist.gif"),
            save_all=True, append_images=pil_frames[1:] + [pil_frames[-1]] * 4,
            duration=240, loop=0)
        for p in frames[1:]:
            os.remove(p)

        fig, ax1 = plt.subplots(figsize=(7.2, 4.4), dpi=150)
        ax1.plot(angles_deg, torques, "o-", color="#1f77b4", lw=2.2, label="Twisting Torque $T_x$")
        ax1.set_xlabel("Applied End Twist Angle $\\theta$ [deg]", fontsize=10)
        ax1.set_ylabel("Total Twisting Torque $T_x$ [N·m]", color="#1f77b4", fontsize=10)
        ax1.tick_params(axis="y", labelcolor="#1f77b4")
        ax1.grid(True, alpha=0.35)

        ax2 = ax1.twinx()
        ax2.plot(angles_deg, np.array(pis) * 1e6, "s--", color="#d62728", lw=1.8, label="Contact Potential $\\Pi_c$")
        ax2.set_ylabel("Contact Potential $\\Pi_c$ [$\\mu$J]", color="#d62728", fontsize=10)
        ax2.tick_params(axis="y", labelcolor="#d62728")

        plt.title("7-Fiber Rope Twist: Torque Response & Inter-Fiber Contact Onset", fontsize=11, fontweight="bold")
        fig.tight_layout()
        fig.savefig(os.path.join(data_dir, "torque_curve.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    run_simulation(generate_plots=True)
