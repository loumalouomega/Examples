"""Plots the tractions of results_<name>.json over the analytical solution. Usage: python3 plot_results.py [name]. Needs matplotlib"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analytical_solution
from MainKratos import FRICTION_COEFFICIENT

name = sys.argv[1] if len(sys.argv) > 1 else "uzawa"
with open(f"results_{name}.json") as file:
    history = json.load(file)

INK, SECONDARY, GRID, NORMAL, TANGENT = "#191919", "#666666", "#e7e7e7", "#257de0", "#eb6834"
plt.rcParams.update({"font.size" : 10, "text.color" : INK, "axes.labelcolor" : SECONDARY, "xtick.color" : SECONDARY, "ytick.color" : SECONDARY})
figure, axes = plt.subplots(1, 3, figsize = (12.0, 4.4), sharey = True)
for axis, time, title in zip(axes, (2.0, 3.0, 4.0), ("Maximum load", "Unloaded", "Maximum reversed load")):
    step = min(history, key = lambda s: abs(s["time"] - time))
    P, Q, a = step["P"], step["Q"], step["a"]
    p0 = 2.0 * P / (np.pi * a)
    x = np.linspace(-1.3, 1.3, 2001) * a
    p = analytical_solution.NormalPressure(x, P, a)
    q = analytical_solution.TangentTraction(x, P, a, FRICTION_COEFFICIENT, Q, step["Q_reversal"])
    axis.axhline(0.0, color = SECONDARY, linewidth = 0.8)
    axis.plot(x / a, p / p0, color = NORMAL, linewidth = 2, label = "Normal, Hertz")
    axis.plot(x / a, q / p0, color = TANGENT, linewidth = 2, label = "Tangent, Cattaneo-Mindlin")
    nodes = np.array(step["x"]) / a
    zone = np.abs(nodes) < 1.3
    for values, color, label in ((step["p"], NORMAL, "Normal, Kratos"), (step["q"], TANGENT, "Tangent, Kratos")):
        axis.plot(nodes[zone], np.array(values)[zone] / p0, "o", color = color, markersize = 6, markeredgecolor = "white", label = label)
    axis.set_title(f"{title}: Q = {Q / (FRICTION_COEFFICIENT * P):.2f} μP", loc = "left", fontsize = 11)
    axis.set_xlabel("x / a")
    axis.grid(color = GRID, linewidth = 0.8)
    axis.set_axisbelow(True)
    axis.tick_params(length = 0)
    for spine in axis.spines.values():
        spine.set_visible(False)
axes[0].set_ylabel("Traction / maximum normal pressure")
figure.legend(*axes[0].get_legend_handles_labels(), loc = "lower center", ncol = 4, frameon = False)
figure.tight_layout(rect = (0.0, 0.07, 1.0, 1.0))
figure.savefig(f"tractions_{name}.png", dpi = 150)
