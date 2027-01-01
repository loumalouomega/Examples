import matplotlib.pyplot as plt
import numpy as np

"""
Plots the fretting loops and the wear, and compares the pressure with the one of Hertz, the area of the loops with the
frictional work, and the wear depth with its relation with the frictional work

Usage: python3 plot_results.py (after MainKratos.py)
"""

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
INK, SECONDARY = "#191919", "#666666"
plt.rcParams.update({
    "font.size" : 9, "axes.titlesize" : 10, "axes.titleweight" : "bold", "axes.titlelocation" : "left", "axes.spines.top" : False, "axes.spines.right" : False,
    "axes.edgecolor" : "#c2c2c2", "axes.labelcolor" : SECONDARY, "xtick.color" : SECONDARY, "ytick.color" : SECONDARY, "text.color" : INK,
    "axes.grid" : True, "grid.color" : "#e7e7e7", "grid.linewidth" : 0.8, "axes.axisbelow" : True, "lines.linewidth" : 2, "legend.frameon" : False})

def Load(name):
    """Returns the columns of a CSV file by name"""
    data = np.genfromtxt(name, delimiter=",", names=True)
    return {column : data[column] for column in data.dtype.names}

RADIUS = 1.0e-2
CONTACT_MODULUS = 2.1e11/(2.0 * (1.0 - 0.3**2))
INITIAL_MU, WORN_MU, CRITICAL_WORK, WEAR_COEFFICIENT = 0.3, 0.6, 5.0e4, 1.0e-13
STEPS = 40 # By cycle, and also in the initial loading
CYCLES = 10
SHADES = {1 : "#9cc5f3", 5 : "#257de0", 10 : "#0f3f78"}

def Integrate(x, y):
    return np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x))

evolution = Load("evolution.csv")
profiles = Load("profiles.csv")
def Profile(cycle):
    return {name : values[profiles["cycle"] == cycle] for name, values in profiles.items()}

normal_force = evolution["normal_force"][STEPS - 1]
half_width = np.sqrt(4.0 * normal_force * RADIUS/(np.pi * CONTACT_MODULUS))
maximum_pressure = 2.0 * normal_force/(np.pi * half_width)
print("Maximum pressure {:.4e} Pa, Hertz {:.4e} Pa".format(Profile(0)["pressure"].max(), maximum_pressure))

figure, axes = plt.subplots(2, 2, figsize=(10.0, 7.4))
((loops, friction), (pressure, wear)) = axes
maximum_ratios = []
for cycle in range(1, CYCLES + 1):
    steps = slice(STEPS * cycle - 1, STEPS * (cycle + 1))
    displacement, ratio = evolution["displacement"][steps], evolution["tangential_force"][steps]/evolution["normal_force"][steps]
    maximum_ratios.append(np.abs(ratio).max())
    profile, previous = Profile(cycle), Profile(cycle - 1)
    loop = Integrate(displacement, evolution["tangential_force"][steps])
    work = Integrate(profile["x"], profile["frictional_work"] - previous["frictional_work"])
    worn = profile["frictional_work"] > 0.0
    wear_depth = WEAR_COEFFICIENT * CRITICAL_WORK/WORN_MU * np.log((WORN_MU * np.exp(profile["frictional_work"]/CRITICAL_WORK) - WORN_MU + INITIAL_MU)/INITIAL_MU)
    error = np.abs(profile["wear_depth"][worn]/wear_depth[worn] - 1.0).max()
    print("Cycle {:2d}: Q/P {:.3f}, loop/frictional work {:.4f}, maximum wear depth {:.2e} m, error of wear against work {:.1e}".format(cycle, maximum_ratios[-1], loop/work, profile["wear_depth"].max(), error))
    if cycle in SHADES:
        loops.plot(displacement * 1.0e6, ratio, color=SHADES[cycle], label="Cycle {}".format(cycle))
        wear.plot(profile["x"] * 1.0e6, profile["wear_depth"] * 1.0e9, color=SHADES[cycle], label="Cycle {}".format(cycle))
loops.set(title="Fretting loops", xlabel="Displacement of the pad [µm]", ylabel="Tangential/normal force")
loops.legend(loc="center")
friction.plot(range(1, CYCLES + 1), maximum_ratios, "o-", color=COLORS[0], markersize=7)
friction.set(title="Maximum tangential/normal force of each cycle", xlabel="Cycle", ylim=(0.25, 0.65), xticks=range(1, CYCLES + 1))
for value, text in ((INITIAL_MU, "Initial coefficient"), (WORN_MU, "Worn coefficient")):
    friction.axhline(value, color=SECONDARY, linewidth=1.0)
    friction.text(CYCLES, value + 0.008, text, color=SECONDARY, ha="right")
x = np.linspace(-half_width, half_width, 401)
pressure.plot(x * 1.0e6, maximum_pressure * np.sqrt(np.maximum(1.0 - (x/half_width)**2, 0.0))/1.0e6, color=SECONDARY, label="Hertz")
profile = Profile(0)
pressure.plot(profile["x"] * 1.0e6, profile["pressure"]/1.0e6, "o", color=COLORS[0], markersize=6, markeredgecolor="white", markeredgewidth=1.0, label="Kratos")
pressure.set(title="Pressure after the normal loading", xlabel="Position [µm]", ylabel="Pressure [MPa]", xlim=(-200.0, 200.0), ylim=(0.0, None))
pressure.legend(loc="upper left")
wear.set(title="Wear depth", xlabel="Position [µm]", ylabel="Depth [nm]", xlim=(-200.0, 200.0), ylim=(0.0, None))
wear.legend(loc="upper left")
figure.tight_layout()
figure.savefig("../data/fretting_wear.png", dpi=200)
