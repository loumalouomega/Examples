import matplotlib.pyplot as plt
import numpy as np

"""
Compares the friction force of the block and the friction coefficient of its nodes with the values of Tribology.json

Usage: python3 plot_results.py (after MainKratos.py)
"""

COLORS = ["#257de0", "#f47230"]
INK, SECONDARY = "#191919", "#666666"
ZONES = ((0.0, 0.03, "Steel", "#f1f1f1"), (0.03, 0.045, "Steel,\nlubricated", "#dbe9f9"), (0.045, 0.06, "Steel", "#f1f1f1"), (0.06, 0.12, "Aluminium", "#fbe9dd"))
plt.rcParams.update({
    "font.size" : 9, "axes.titlesize" : 10, "axes.titleweight" : "bold", "axes.titlelocation" : "left", "axes.spines.top" : False, "axes.spines.right" : False,
    "axes.edgecolor" : "#c2c2c2", "axes.labelcolor" : SECONDARY, "xtick.color" : SECONDARY, "ytick.color" : SECONDARY, "text.color" : INK,
    "axes.axisbelow" : True, "lines.linewidth" : 2, "legend.frameon" : False})

BLOCK_POSITION, BLOCK_LENGTH = 2.0e-3, 2.0e-2

def Load(name):
    """Returns the columns of a CSV file by name"""
    data = np.genfromtxt(name, delimiter=",", names=True)
    return {column : data[column] for column in data.dtype.names}

def FrictionCoefficient(x, slip):
    """The friction coefficient of Tribology.json in a position of the strip, with the slip accumulated by the block"""
    steel = np.where((x > 0.03) & (x < 0.045), 0.05, 0.2)
    aluminium = 0.3 * np.interp(slip, [0.04, 0.09], [1.0, 1.3]) * (1.0 + 0.25 * np.sin(2.0 * np.pi * x/0.04))
    return np.where(x < 0.06, steel, aluminium)

evolution, profiles = Load("evolution.csv"), Load("profiles.csv")
sliding = slice(2, None) # The first step presses the block, and the second one starts the slip
slip = evolution["displacement"][1:-1] # At the beginning of each step
ratio = (np.abs(evolution["tangential_force"])/evolution["normal_force"])[sliding]
points = BLOCK_LENGTH * (np.arange(400) + 0.5)/400
expected = np.array([FrictionCoefficient(BLOCK_POSITION + s + points, s).mean() for s in slip])
error = np.abs(ratio - expected)
print("Friction force/normal force: maximum difference {:.4f}, mean difference {:.4f}".format(error.max(), error.mean()))

figure, (force, nodes) = plt.subplots(2, 1, figsize=(9.0, 7.0), sharex=True)
for axis in (force, nodes):
    for start, end, name, color in ZONES:
        axis.axvspan(start * 1.0e3, end * 1.0e3, color=color, linewidth=0.0, zorder=0)
for start, end, name, color in ZONES:
    force.text(500.0 * (start + end), 0.49, name, ha="center", va="top", color=SECONDARY)

center = (BLOCK_POSITION + 0.5 * BLOCK_LENGTH + slip) * 1.0e3
force.plot(center, expected, color=SECONDARY, linewidth=1.5, label="Mean of the definition in the length of the block")
force.plot(center[::4], ratio[::4], "o", color=COLORS[0], markersize=6, markeredgecolor="white", markeredgewidth=1.0, label="Kratos")
force.set(title="Friction force/normal force", xlabel="Position of the center of the block [mm]", ylim=(0.0, 0.5))
force.tick_params(labelbottom=True)
force.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86))

for i, time in enumerate((20, 75, 120, 185)):
    step = profiles["time"] == time
    x, coefficient = profiles["x"][step], profiles["friction_coefficient"][step]
    line = np.linspace(x[0], x[-1], 801)
    nodes.plot(line * 1.0e3, FrictionCoefficient(line, 5.0e-4 * (time - 2)), color=SECONDARY, linewidth=1.5, label="Definition" if i == 0 else None)
    nodes.plot(x * 1.0e3, coefficient, "o", color=COLORS[0], markersize=6, markeredgecolor="white", markeredgewidth=1.0, label="Nodes of the block" if i == 0 else None)
nodes.set(title="Friction coefficient in the nodes of the block, in four steps", xlabel="Position in the strip [mm]", xlim=(0.0, 120.0), ylim=(0.0, 0.5))
nodes.legend(loc="upper left")
figure.tight_layout()
figure.savefig("../data/sliding_over_materials.png", dpi=200)
