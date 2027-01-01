import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

COLORS = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
SEQUENTIAL = LinearSegmentedColormap.from_list("blue", ("#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"))
plt.rcParams.update({
    "figure.dpi": 150, "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "axes.titlesize": 10,
    "axes.titlelocation": "left", "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
    "legend.frameon": False})

import os

NAMES = {"oss": "OSS", "dynamic_oss": "OSS, dynamic subscales", "smagorinsky": "Smagorinsky", "wale": "WALE", "vreman": "Vreman"}
results = {name: np.loadtxt(name + ".dat", unpack=True) for name in NAMES if os.path.exists(name + ".dat")}
figure, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
for (name, label), color in zip(NAMES.items(), COLORS):
    if name in results:
        time, energy, _ = results[name]
        axes[0].plot(time, energy, color=color, label=label)
        axes[1].plot(time, -np.gradient(energy, time), color=color)
        if name != "oss" and "oss" in results:
            axes[2].plot(time, 100.0 * (energy / np.interp(time, *results["oss"][:2]) - 1.0), color=color)
axes[0].set(title="Kinetic energy", xlabel="Time", ylim=(0.0, None))
axes[1].set(title="Dissipation rate of the kinetic energy", xlabel="Time", ylim=(0.0, None))
axes[2].set(title="Energy: difference with OSS alone [%]", xlabel="Time")
figure.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=5)
figure.savefig("../data/taylor_green_energy.png")
