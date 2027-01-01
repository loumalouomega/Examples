"""Creates the figures of the README from the results of MainKratos.py (matplotlib is required)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from MainKratos import AXIS_STEP, CASES, POISSON_RATIO, RADIUS

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE = "#257de0", "#f47230"
LABELS = {"hertz_sphere_plane" : "Sphere on rigid plane", "hertz_two_spheres" : "Two spheres"}

plt.rcParams.update({"font.size" : 10, "axes.edgecolor" : MUTED, "axes.labelcolor" : INK, "xtick.color" : MUTED, "ytick.color" : MUTED, "text.color" : INK,
                     "axes.spines.top" : False, "axes.spines.right" : False, "axes.grid" : True, "grid.color" : GRID, "axes.axisbelow" : True, "legend.frameon" : False})
MARKER = {"marker" : "o", "markersize" : 6, "linestyle" : "none", "markeredgecolor" : "white", "markeredgewidth" : 0.8}


def Load(name, suffix, mortar_type = "ALMContactFrictionless"):
    return np.loadtxt(f"results/{name}_{mortar_type}_{suffix}.csv", delimiter=",", skiprows=1).T


def PlotPressure():
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True, layout="constrained")
    for axis, name in zip(axes, CASES):
        _, _, _, hertz_radius, hertz_pressure = Load(name, "evolution")[:, -1]
        radius = np.linspace(0.0, 1.0, 200)
        axis.plot(radius, np.sqrt(1.0 - radius**2), color=INK, linewidth=1.5, label="Hertz")
        for mortar_type, color, size, label in (("ALMContactFrictionless", BLUE, 8, "ALM, scalar multiplier"), ("ALMContactFrictionlessComponents", ORANGE, 4, "ALM, vector multiplier")):
            r, p = Load(name, "pressure", mortar_type)
            axis.plot(r / hertz_radius, p / hertz_pressure, color=color, label=label, **{**MARKER, "markersize" : size})
        axis.set_title(f"{LABELS[name]} (a/R = {hertz_radius / RADIUS:.2f})", fontsize=10, loc="left")
        axis.set_xlabel("r / a (Hertz)")
        axis.set_ylim(0.0, 1.2)
    axes[0].set_ylabel("Contact pressure / p0 (Hertz)")
    axes[0].legend(loc="lower left")
    figure.savefig("../data/pressure.png", dpi=150)


def PlotConvergence():
    figure, axis = plt.subplots(figsize=(6, 3.6), layout="constrained")
    axis.axhline(1.0, color=MUTED, linewidth=1.5, linestyle=(0, (4, 2.7)), label="Hertz")
    for name, color in zip(CASES, (BLUE, ORANGE)):
        _, _, pressure, hertz_radius, hertz_pressure = Load(name, "evolution")
        axis.plot(hertz_radius / RADIUS, pressure / hertz_pressure, color=color, label=LABELS[name], **{**MARKER, "linestyle" : "-", "linewidth" : 2, "markersize" : 8})
    axis.set_xlim(0.0, None)
    axis.set_ylim(0.95, 1.10)
    axis.set_xlabel("a / R (Hertz)")
    axis.set_ylabel("Maximum pressure / p0 (Hertz)")
    axis.legend(loc="lower right")
    figure.savefig("../data/convergence.png", dpi=150)


def PlotAxis():
    _, _, _, hertz_radius, hertz_pressure = Load("hertz_sphere_plane", "evolution")[:, AXIS_STEP - 1]
    height, axial, radial, hoop = Load("hertz_sphere_plane", "axis")
    z = np.linspace(1.0e-6, 3.0, 300)
    hertz_axial = -1.0 / (1.0 + z**2)
    hertz_radial = -((1.0 + POISSON_RATIO) * (1.0 - z * np.arctan(1.0 / z)) - 0.5 / (1.0 + z**2))
    figure, axis = plt.subplots(figsize=(6, 3.6), layout="constrained")
    inside = height < 3.0 * hertz_radius
    depth = height[inside] / hertz_radius
    for reference in (hertz_axial, hertz_radial, np.abs(hertz_axial - hertz_radial)):
        axis.plot(z, reference, color=INK, linewidth=1.5, label="Hertz" if reference is hertz_axial else None)
    for values, color, size, label in ((axial, BLUE, 7, "Axial stress"), (radial, ORANGE, 9, "Radial stress"), (hoop, "#00b894", 4.5, "Hoop stress"), (np.abs(axial - radial), MUTED, 7, "Von Mises stress")):
        axis.plot(depth, values[inside] / hertz_pressure, color=color, label=label, **{**MARKER, "markersize" : size})
    axis.set_xlim(0.0, 3.0)
    axis.set_xlabel("Distance to the contact surface / a (Hertz)")
    axis.set_ylabel("Stress / p0 (Hertz)")
    axis.legend(loc="lower right", ncols=2)
    figure.savefig("../data/axis_stress.png", dpi=150)


if __name__ == "__main__":
    PlotPressure()
    PlotConvergence()
    PlotAxis()
