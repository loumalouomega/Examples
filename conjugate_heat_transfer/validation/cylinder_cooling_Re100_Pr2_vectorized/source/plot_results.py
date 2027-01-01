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
figure, axes = plt.subplots(2, 1, figsize=(8, 4.6), layout="constrained")
for axis, values, label, title in zip(axes, (np.linalg.norm(d["VELOCITY"], axis=1), d["TEMPERATURE"]), ("|v| [m/s]", "T [K]"), ("Velocity", "Temperature of the fluid and the solid")):
    image = axis.tripcolor(*d["X"].T, d["connectivity"], values, shading="gouraud", cmap=SEQUENTIAL)
    axis.set(aspect="equal", xticks=[], yticks=[], title=title, xlim=(0.0, 4.0), ylim=(0.5, 1.5))
    axis.grid(False)
    axis.spines[:].set_visible(False)
    figure.colorbar(image, ax=axis, label=label, shrink=0.8)
figure.savefig("../data/cylinder_cooling_fields.png")

time, mean_T, max_T, interface_T = np.loadtxt("cylinder.dat", usecols=(0, 1, 2, 3), unpack=True)
figure, axis = plt.subplots(figsize=(6, 3.4), layout="constrained")
for values, label, color in zip((max_T, mean_T, interface_T), ("Maximum", "Mean", "Mean in the interface"), COLORS):
    axis.plot(time, values, color=color, label=label)
axis.set(title="Temperature of the cylinder [K]", xlabel="Time [s]")
axis.legend()
figure.savefig("../data/cylinder_cooling_temperatures.png")
