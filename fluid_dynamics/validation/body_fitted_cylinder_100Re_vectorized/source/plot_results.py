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
figure, axes = plt.subplots(2, 1, figsize=(8, 4.2), layout="constrained")
speed = np.linalg.norm(d["VELOCITY"], axis=1)
for axis, values, label, title in zip(axes, (speed, d["MIXTURE_FRACTION"]), ("|v| [m/s]", "c"), ("Velocity", "Scalar injected in the upper half of the inlet")):
    image = axis.tripcolor(*d["X"].T, d["connectivity"], values, shading="gouraud", cmap=SEQUENTIAL)
    axis.set(aspect="equal", xticks=[], yticks=[], title=title)
    axis.grid(False)
    axis.spines[:].set_visible(False)
    figure.colorbar(image, ax=axis, label=label)
figure.savefig("../data/cylinder_100Re_fields.png")

time, drag, lift = np.loadtxt("cylinder.dat", usecols=(0, 1, 2), unpack=True)
figure, axes = plt.subplots(1, 2, figsize=(8, 3), layout="constrained")
for axis, force, color, title in zip(axes, (drag, lift), COLORS, ("Drag coefficient", "Lift coefficient")):
    axis.plot(time, force / (0.5 * 0.2), color=color, linewidth=1.5)
    axis.set(title=title, xlabel="Time [s]")
axes[0].set_ylim(2.0, 4.0)
figure.savefig("../data/cylinder_100Re_forces.png")
