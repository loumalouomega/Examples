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

d = np.load("final_fields.npz")
figure, axes = plt.subplots(3, 1, figsize=(8, 5.6), layout="constrained")
for axis, name, title, label in zip(axes, ("VELOCITY_X", "PRESSURE", "TEMPERATURE"), ("Horizontal velocity", "Pressure", "Temperature"), ("[m/s]", "[Pa]", "[K]")):
    image = axis.tripcolor(*d["X"].T, d["connectivity"], d[name], shading="gouraud", cmap=SEQUENTIAL)
    axis.plot([1, 4, 4, 1, 1, 4], [0, 0, 1, 1, 0.5, 0.5], color=INK, linewidth=0.8)
    axis.plot([1, 1], [0, 1], color=INK, linewidth=0.8)
    axis.set(aspect="equal", xticks=[], yticks=[], title=title)
    axis.grid(False)
    axis.spines[:].set_visible(False)
    figure.colorbar(image, ax=axis, label=label)
figure.savefig("../data/packed_bed_fields.png")

time, T, c = np.loadtxt("outlet.dat", usecols=(0, 1, 2), unpack=True)
figure, axis = plt.subplots(figsize=(6, 3.2), layout="constrained")
axis.plot(time, c, color=COLORS[0], label="Scalar")
axis.plot(time, T, color=COLORS[1], label="Temperature [K]")
axis.set(title="Flow-weighted values in the outlet", xlabel="Time [s]")
axis.legend()
figure.savefig("../data/packed_bed_outlet.png")
