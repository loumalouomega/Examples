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
X = 1.0e3 * d["X"]
figure, axes = plt.subplots(2, 1, figsize=(9, 5), layout="constrained")
sections = ((0.0, d["TEMPERATURE"] - 273.15, "Temperature in the middle of the fin", "[°C]"),
            (3.0, np.linalg.norm(d["VELOCITY"], axis=1), "Velocity in the middle of the gap", "[m/s]"))
for axis, (z, values, title, label) in zip(axes, sections):
    section = np.abs(X[:, 2] - z) < 1.0e-6
    x, y = np.unique(X[section, 0]), np.unique(X[section, 1])
    order = np.lexsort((X[section, 0], X[section, 1]))
    image = axis.pcolormesh(x, y, values[section][order].reshape(len(y), len(x)), shading="gouraud", cmap=SEQUENTIAL)
    axis.plot([15, 15, 35, 35], [0, 12, 12, 0], color=INK, linewidth=1.0, linestyle="-" if z == 0.0 else "--")
    axis.set(aspect="equal", title=title, xlabel="x [mm]", ylabel="y [mm]")
    axis.grid(False)
    axis.spines[:].set_visible(False)
    figure.colorbar(image, ax=axis, label=label, shrink=0.9)
figure.savefig("../data/heat_sink_fields.png")

time, T, _, heat = np.loadtxt("heat_sink.dat", usecols=(0, 1, 2, 3), unpack=True)
figure, axes = plt.subplots(1, 2, figsize=(9, 3.2), layout="constrained")
axes[0].plot(time, T - 273.15, color=COLORS[1])
axes[0].set(title="Maximum temperature [°C]", xlabel="Time [s]")
axes[1].axhline(1.0, linestyle="--", color=MUTED, linewidth=1.5, label="Balance")
axes[1].plot(time, heat, color=COLORS[0], label="Computed")
axes[1].set(title="Heat through the outlet / power of the chip", xlabel="Time [s]")
axes[1].legend()
figure.savefig("../data/heat_sink_evolution.png")
