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

NAMES = {"oss": "OSS", "crosswind": "OSS + crosswind diffusion", "fct": "FCT"}
d = np.load("final_fields.npz")
X = d["X"]

# Fields, with the values out of the bounds [0, 1] in two different colors
colormap = SEQUENTIAL.with_extremes(under=COLORS[4], over=COLORS[1])
figure, axes = plt.subplots(1, 4, figsize=(11, 3.3), layout="constrained")
for axis, (name, title) in zip(axes, {"exact": "Exact", **NAMES}.items()):
    image = axis.tripcolor(*X.T, d["connectivity"], d[name], shading="gouraud", cmap=colormap, vmin=-0.01, vmax=1.01)
    axis.set(aspect="equal", xticks=[], yticks=[], title=f"{title}\n[{d[name].min():.2f}, {d[name].max():.2f}]")
    axis.grid(False)
    axis.spines[:].set_visible(False)
figure.colorbar(image, ax=axes, shrink=0.8, extend="both", label="Temperature")
figure.savefig("../data/solid_body_rotation_fields.png")

# Sections through the slotted cylinder and through the cone
figure, axes = plt.subplots(1, 2, figsize=(9, 3.4), layout="constrained")
for axis, y, title in zip(axes, (0.75, 0.25), ("Slotted cylinder, y = 0.75", "Cone, y = 0.25")):
    section = np.where(np.abs(X[:, 1] - y) < 1.0e-9)[0]
    section = section[(X[section, 0] > 0.28) & (X[section, 0] < 0.72)]
    section = section[np.argsort(X[section, 0])]
    axis.plot(X[section, 0], d["exact"][section], "--", color=MUTED, linewidth=1.5, label="Exact")
    for (name, label), color in zip(NAMES.items(), COLORS):
        axis.plot(X[section, 0], d[name][section], color=color, label=label)
    axis.set(title=title, xlabel="x [m]", ylabel="Temperature")
figure.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=4)
figure.savefig("../data/solid_body_rotation_sections.png")
