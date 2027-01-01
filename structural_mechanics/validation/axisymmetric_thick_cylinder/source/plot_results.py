"""Creates the figures of the README from the results of MainKratos.py (matplotlib is required)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from create_mesh import INNER_RADIUS
from MainKratos import PRESSURE

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE = "#257de0", "#f47230"

plt.rcParams.update({"font.size" : 10, "axes.edgecolor" : MUTED, "axes.labelcolor" : INK, "xtick.color" : MUTED, "ytick.color" : MUTED, "text.color" : INK,
                     "axes.spines.top" : False, "axes.spines.right" : False, "axes.grid" : True, "grid.color" : GRID, "axes.axisbelow" : True, "legend.frameon" : False})


def Load(name):
    return np.loadtxt(f"results/{name}.csv", delimiter=",", skiprows=1).T


def Marker(size, color):
    return {"color" : color, "marker" : "o", "markersize" : size, "linestyle" : "none", "markeredgecolor" : "white", "markeredgewidth" : 0.8}


if __name__ == "__main__":
    # Displacement
    figure, axis = plt.subplots(figsize=(6, 3.8), layout="constrained")
    pressure, displacement = Load("reference_history")
    axis.plot(pressure * 1.0e-3, displacement / INNER_RADIUS, color=INK, linewidth=1.5, label="Semi-analytical (total Lagrangian)")
    for element, color, label in (("TotalLagrangian", BLUE, "Total Lagrangian"), ("UpdatedLagrangian", ORANGE, "Updated Lagrangian")):
        pressure, displacement = Load(f"solid_{element}_history")
        axis.plot(pressure * 1.0e-3, displacement / INNER_RADIUS, color=color, marker="s", markersize=11, markerfacecolor="none", markeredgewidth=1.5, linestyle="none", label=label + ", 3D")
        pressure, displacement = Load(f"axisymmetric_{element}_history")
        axis.plot(pressure * 1.0e-3, displacement / INNER_RADIUS, label=label + ", axisymmetric", **Marker(7, color))
    axis.set_xlim(0.0, 104.0)
    axis.set_ylim(0.0, None)
    axis.set_xlabel("Pressure [kPa]")
    axis.set_ylabel("Displacement of the inner surface / radius")
    axis.legend(loc="upper left")
    figure.savefig("../data/displacement.png", dpi=150)

    # Stresses
    figure, axes = plt.subplots(1, 2, figsize=(9, 4.2), sharey=True, layout="constrained")
    for axis, element, title in zip(axes, ("TotalLagrangian", "UpdatedLagrangian"), ("Total Lagrangian (second Piola-Kirchhoff stress)", "Updated Lagrangian (Cauchy stress)")):
        if element == "TotalLagrangian":
            radius, _, radial, hoop = Load("reference_profile")
            for i, stress in enumerate((radial, hoop)):
                axis.plot(radius, stress / PRESSURE, color=INK, linewidth=1.5, label="Semi-analytical" if i == 0 else None)
        for name, size, label in (("solid", None, ", 3D"), ("axisymmetric", 5, ", axisymmetric")):
            radius, _, radial, hoop = Load(f"{name}_{element}_profile")
            for stress, color, component in ((radial, BLUE, "Radial"), (hoop, ORANGE, "Hoop")):
                style = {"color" : color, "marker" : "s", "markersize" : 9, "markerfacecolor" : "none", "markeredgewidth" : 1.2, "linestyle" : "none"} if size is None else Marker(size, color)
                axis.plot(radius[::2], stress[::2] / PRESSURE, label=component + label, **style)
        axis.set_title(title, fontsize=10, loc="left")
        axis.set_xlabel("Initial radius [m]")
    axes[0].set_ylabel("Stress / pressure")
    figure.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=5)
    figure.savefig("../data/stress.png", dpi=150)
