"""Creates the figures of the README from the results of MainKratos.py (matplotlib is required)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from create_mesh import INNER_RADIUS, OUTER_RADIUS, LENGTH
from MainKratos import FRICTION_COEFFICIENTS, LamePressure

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
COLORS = ("#257de0", "#f47230", "#00b894")

plt.rcParams.update({"font.size" : 10, "axes.edgecolor" : MUTED, "axes.labelcolor" : INK, "xtick.color" : MUTED, "ytick.color" : MUTED, "text.color" : INK,
                     "axes.spines.top" : False, "axes.spines.right" : False, "axes.grid" : True, "grid.color" : GRID, "axes.axisbelow" : True, "legend.frameon" : False})
MARKER = {"marker" : "o", "linestyle" : "none", "markeredgecolor" : "white", "markeredgewidth" : 0.8}


if __name__ == "__main__":
    # Stresses in the thickness
    pressure, a, b = LamePressure(), INNER_RADIUS, OUTER_RADIUS
    radius, radial, hoop = np.loadtxt("results/Frictionless_profile.csv", delimiter=",", skiprows=1).T
    hub = np.linspace(a, b, 100)
    factor = pressure * a**2 / (b**2 - a**2)
    figure, axis = plt.subplots(figsize=(6, 3.8), layout="constrained")
    axis.plot([0.0, a], [-pressure * 1.0e-6] * 2, color=INK, linewidth=1.5, label="Lamé")
    for sign in (-1.0, 1.0):
        axis.plot(hub, factor * (1.0 + sign * b**2 / hub**2) * 1.0e-6, color=INK, linewidth=1.5)
    axis.plot(radius, radial * 1.0e-6, color=COLORS[0], markersize=8, label="Radial stress", **MARKER)
    axis.plot(radius, hoop * 1.0e-6, color=COLORS[1], markersize=5, label="Hoop stress", **MARKER)
    axis.set_xlim(0.0, b)
    axis.set_xlabel("Radius [m]")
    axis.set_ylabel("Stress [MPa]")
    axis.legend(loc="upper left")
    figure.savefig("../data/stress.png", dpi=150)

    # Push-out force
    figure, axis = plt.subplots(figsize=(6, 3.8), layout="constrained")
    for i, (friction_coefficient, color) in enumerate(zip(FRICTION_COEFFICIENTS, COLORS)):
        displacement, reaction, _ = np.loadtxt(f"results/Frictional_{friction_coefficient:.2f}_push_out.csv", delimiter=",", skiprows=1).T
        force = friction_coefficient * pressure * 2.0 * np.pi * a * LENGTH * 1.0e-3
        axis.axhline(force, color=MUTED, linewidth=1.5, linestyle=(0, (4, 2.7)), label="Analytical" if i == 0 else None)
        axis.plot(displacement * 1.0e3, reaction * 1.0e-3, color=color, linewidth=2, marker="o", markersize=7, markeredgecolor="white", markeredgewidth=0.8, label=f"Friction coefficient {friction_coefficient:.2f}")
    axis.set_xlim(0.0, None)
    axis.set_ylim(0.0, 230.0)
    axis.set_xlabel("Displacement of the base of the shaft [mm]")
    axis.set_ylabel("Push-out force [kN]")
    handles, labels = axis.get_legend_handles_labels()
    axis.legend(handles[1:] + handles[:1], labels[1:] + labels[:1], loc="upper left", ncols=2)
    figure.savefig("../data/push_out.png", dpi=150)
