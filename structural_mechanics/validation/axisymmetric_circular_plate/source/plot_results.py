"""Creates the figure of the README from the results of MainKratos.py (matplotlib is required)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from create_mesh import RADIUS, THICKNESS
from MainKratos import YOUNG_MODULUS, POISSON_RATIO, PRESSURE
from reference_solution import KirchhoffPlate, VonKarmanPlate

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
CASES = (("SmallDisplacement", "#257de0", 7, "Small displacement"), ("TotalLagrangian", "#f47230", 9, "Total Lagrangian"), ("UpdatedLagrangian", "#00b894", 4.5, "Updated Lagrangian"))

plt.rcParams.update({"font.size" : 10, "axes.edgecolor" : MUTED, "axes.labelcolor" : INK, "xtick.color" : MUTED, "ytick.color" : MUTED, "text.color" : INK,
                     "axes.spines.top" : False, "axes.spines.right" : False, "axes.grid" : True, "grid.color" : GRID, "axes.axisbelow" : True, "legend.frameon" : False})

if __name__ == "__main__":
    figure, axis = plt.subplots(figsize=(6, 3.8), layout="constrained")
    pressure = np.linspace(0.0, PRESSURE, 50)
    for theory, style, label in ((KirchhoffPlate, (0, (4, 2.7)), "Kirchhoff theory"), (VonKarmanPlate, "-", "von Kármán theory")):
        deflection = [0.0] + [theory(p, RADIUS, THICKNESS, YOUNG_MODULUS, POISSON_RATIO) / THICKNESS for p in pressure[1:]]
        axis.plot(pressure * 1.0e-6, deflection, color=INK, linewidth=1.5, linestyle=style, label=label)
    for element, color, size, label in CASES:
        pressure, deflection, _ = np.loadtxt(f"results/{element}.csv", delimiter=",", skiprows=1).T
        axis.plot(pressure * 1.0e-6, deflection / THICKNESS, color=color, marker="o", markersize=size, markeredgecolor="white", markeredgewidth=0.8, linestyle="none", label=label)
    axis.set_xlim(0.0, 1.03)
    axis.set_ylim(0.0, None)
    axis.set_xlabel("Pressure [MPa]")
    axis.set_ylabel("Deflection of the center / thickness")
    axis.legend(loc="upper left")
    figure.savefig("../data/deflection.png", dpi=150)
