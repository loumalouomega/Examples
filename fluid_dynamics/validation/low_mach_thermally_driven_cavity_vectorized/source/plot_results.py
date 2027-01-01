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
X = d["X"] / d["X"].max()
speed = np.linalg.norm(d["VELOCITY"], axis=1)
density = 101325.0 * np.loadtxt("cavity.dat")[-1, 3] / (287.0 * d["TEMPERATURE"])
figure, axes = plt.subplots(1, 3, figsize=(10, 3.2), layout="constrained")
for axis, values, title in zip(axes, (d["TEMPERATURE"], density, speed), ("Temperature [K]", "Density [kg/m³]", "Velocity [m/s]")):
    image = axis.tripcolor(*X.T, d["connectivity"], values, shading="gouraud", cmap=SEQUENTIAL)
    axis.tricontour(*X.T, d["connectivity"], values, 10, colors="white", linewidths=0.5)
    axis.set(aspect="equal", xticks=[], yticks=[], title=title)
    axis.grid(False)
    axis.spines[:].set_visible(False)
    figure.colorbar(image, ax=axis, shrink=0.9)
figure.savefig("../data/low_mach_cavity_fields.png")

time, Nu_hot, Nu_cold, P = np.loadtxt("cavity.dat", unpack=True)
figure, axes = plt.subplots(1, 2, figsize=(9, 3.2), layout="constrained")
axes[0].axhline(8.6866, linestyle="--", color=MUTED, linewidth=1.5, label="Reference, 8.6866")
axes[0].plot(time, Nu_hot, color=COLORS[1], label="Hot wall")
axes[0].plot(time, Nu_cold, color=COLORS[0], label="Cold wall")
axes[0].set(title="Nusselt number", xlabel="Time [s]")
axes[0].legend()
axes[1].axhline(0.924487, linestyle="--", color=MUTED, linewidth=1.5, label="Reference, 0.924487")
axes[1].plot(time, P, color=COLORS[0], label="Computed")
axes[1].set(title="Thermodynamic pressure, P/P$_0$", xlabel="Time [s]")
axes[1].legend()
figure.savefig("../data/low_mach_cavity_convergence.png")
