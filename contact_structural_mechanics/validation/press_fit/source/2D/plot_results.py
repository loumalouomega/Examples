import json

import matplotlib.pyplot as plt
import numpy as np

"""
Compares the press fit with several frictional laws: the reaction, and the tractions of the nodes with the thresholds
of the laws

Usage: python3 plot_results.py (after MainKratos_frictional_laws.py)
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

def CreateThresholds(laws):
    """The threshold of each law as a function of the pressure"""
    mu = laws["Coulomb"]["parameters"]["FRICTION_COEFFICIENT"]
    limit = laws["CappedCoulomb"]["parameters"]["TRESCA_FRICTION_THRESHOLD"]
    k, n, p0 = (laws["PowerLaw"]["parameters"][name] for name in ("FRICTION_POWER_COEFFICIENT", "FRICTION_POWER_EXPONENT", "FRICTION_REFERENCE_PRESSURE"))
    m, ky = (laws["WanheimBay"]["parameters"][name] for name in ("FRICTION_FACTOR", "FRICTION_SHEAR_YIELD_STRESS"))
    s1 = ky * (1.0 - np.sqrt(1.0 - m))
    p1 = ky * (1.0 + 0.5 * np.pi + np.arccos(m) + np.sqrt(1.0 - m**2))/(1.0 + np.sqrt(1.0 - m))
    return {
        "Coulomb"             : lambda p: mu * p,
        "CappedCoulomb"       : lambda p: np.minimum(mu * p, limit),
        "SmoothCappedCoulomb" : lambda p: limit * np.tanh(mu * p/limit),
        "PowerLaw"            : lambda p: np.where(p < p0, k * p0**(n - 1.0) * p, k * np.maximum(p, p0)**n),
        "WanheimBay"          : lambda p: np.where(p <= p1, s1/p1 * p, s1 + (m * ky - s1) * (1.0 - np.exp((p1 - p) * s1/((m * ky - s1) * p1))))
    }

with open("frictional_laws.json", 'r') as laws_file:
    thresholds = CreateThresholds(json.load(laws_file))

figure, (left, right) = plt.subplots(1, 2, figsize=(10.0, 4.4))
for (name, threshold), color in zip(thresholds.items(), COLORS):
    reaction = Load("reaction_{}.csv".format(name))
    left.plot(reaction["time"], reaction["reaction"]/1.0e7, color=color, label=name)

    tractions = Load("tractions_{}.csv".format(name))
    pressure, traction = tractions["pressure"], np.abs(tractions["tangential_traction"])
    loaded = (tractions["slip"] == 1) & (pressure > 1.0e5)
    error = np.abs(traction[loaded]/threshold(pressure[loaded]) - 1.0)
    print("{:20s} maximum reaction {:.3e}, final reaction {:.3e}, error of the traction: 99% of the nodes below {:.1e}".format(name, reaction["reaction"].max(), reaction["reaction"][-1], np.percentile(error, 99)))
    p = np.linspace(0.0, 1.2e9, 400)
    right.plot(p/1.0e6, threshold(p)/1.0e6, color=color, label=name)
    # Some of the nodes, one for each interval of pressure
    selected = [np.flatnonzero(loaded & (pressure >= a) & (pressure < a + 4.0e6))[:1] for a in np.linspace(3.0e7, 1.1e9, 12)]
    selected = np.concatenate(selected)
    right.plot(pressure[selected]/1.0e6, traction[selected]/1.0e6, "o", markersize=6, color=color, markeredgecolor="white", markeredgewidth=1.0)
left.set(title="Horizontal reaction", xlabel="Time [s]", ylabel="Reaction [1e7 N]", xlim=(0.0, None), ylim=(0.0, None))
right.set(title="Traction of the sliding nodes (dots) and law (lines)", xlabel="Contact pressure [MPa]", ylabel="Tangential traction [MPa]", xlim=(0.0, 1200.0), ylim=(0.0, 80.0))
left.legend()
figure.tight_layout()
figure.savefig("../../data/frictional_laws_2d.png", dpi=200)
