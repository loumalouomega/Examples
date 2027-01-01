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

from matplotlib.colors import LogNorm

from MainKratos import ExactVelocity, MAXIMUM_VISCOSITIES

d = np.load("final_fields.npz")
X = d["X"]
r = np.linalg.norm(X, axis=1)
figure, (profile, field) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
r_line = np.linspace(1.0, 2.0, 400)
for limit, color in zip(MAXIMUM_VISCOSITIES, COLORS):
    v = d[f"v_{limit:g}"]
    radii = np.unique(r.round(9))
    profile.plot(radii, [v[np.abs(r - radius) < 1.0e-6].mean() for radius in radii], "o", color=color, markersize=5, markeredgecolor="white", label=f"Computed, maximum viscosity {limit:g}")
    profile.plot(r_line, ExactVelocity(r_line, limit)[0], color=color, linewidth=1.0)
ideal_velocity, yield_radius = ExactVelocity(r_line)
profile.plot(r_line, ideal_velocity, "--", color=MUTED, linewidth=1.5, label="Exact, ideal Bingham fluid")
profile.set(title="Tangential velocity [m/s] (thin lines: exact with maximum viscosity)", xlabel="r [m]")
profile.legend()

image = field.tripcolor(*X.T, d["connectivity"], d[f"mu_{MAXIMUM_VISCOSITIES[-1]:g}"], cmap=SEQUENTIAL, norm=LogNorm())
angle = np.linspace(0.0, 2.0 * np.pi, 200)
field.plot(yield_radius * np.cos(angle), yield_radius * np.sin(angle), "--", color=INK, linewidth=1.5)
field.set(aspect="equal", xticks=[], yticks=[], title=f"Apparent viscosity, maximum {MAXIMUM_VISCOSITIES[-1]:g} (dashed: exact yield surface)")
field.grid(False)
field.spines[:].set_visible(False)
figure.colorbar(image, ax=field, label="Viscosity [Pa·s]")
figure.savefig("../data/bingham_couette.png")
