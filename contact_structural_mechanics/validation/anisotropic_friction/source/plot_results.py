import json

import matplotlib.pyplot as plt
import numpy as np

"""
Compares the friction force with the analytical one, which is in the ellipse of the friction coefficients, with the
direction given by the slip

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

with open("cases.json", 'r') as cases_file:
    cases = json.load(cases_file)

ANGLE = np.radians(30.0) # Of the first material direction

def ToMaterial(x, y):
    return np.array([np.cos(ANGLE) * x + np.sin(ANGLE) * y, -np.sin(ANGLE) * x + np.cos(ANGLE) * y])

def FrictionCoefficients(slip, parameters):
    """The friction force divided by the normal force, in the material directions"""
    mu = (parameters["FRICTION_COEFFICIENT"], parameters.get("FRICTION_COEFFICIENT_2", parameters["FRICTION_COEFFICIENT"]))
    nu = (parameters.get("SLIP_POTENTIAL_COEFFICIENT_1", mu[0]), parameters.get("SLIP_POTENTIAL_COEFFICIENT_2", mu[1]))
    direction = np.array([nu[0]**2 * slip[0], nu[1]**2 * slip[1]])
    return direction/np.hypot(direction[0]/mu[0], direction[1]/mu[1])

def Deviation(slip, friction):
    """The angle from the slip to the friction force, in degrees"""
    return np.degrees(np.arctan2(slip[0] * friction[1] - slip[1] * friction[0], slip[0] * friction[0] + slip[1] * friction[1]))

figure, (left, right) = plt.subplots(1, 2, figsize=(10.0, 4.6))
for (name, parameters), color, marker, size in zip(cases.items(), COLORS, ("o", "s", "D"), (6, 9, 5)):
    results = {column : values[2:] for column, values in Load(name + ".csv").items()}
    slip = ToMaterial(results["slip_x"], results["slip_y"])
    friction = ToMaterial(results["friction_x"], results["friction_y"])/results["normal_force"]
    error = np.hypot(*(friction - FrictionCoefficients(slip, parameters)))
    print("{:15s} maximum error of the friction coefficient {:.1e}".format(name, error.max()))

    label = name.replace("_", " ").capitalize()
    angle = np.linspace(0.0, 2.0 * np.pi, 361)
    reference_slip = np.array([np.cos(angle), np.sin(angle)])
    reference = FrictionCoefficients(reference_slip, parameters)
    if name != "non_associated": # The ellipse is the one of the associated case
        left.plot(*reference, color=color, linewidth=1.5)
    right.plot(np.degrees(angle), Deviation(reference_slip, reference), color=color, linewidth=1.5)
    left.plot(*friction[:, ::6], marker, color=color, markersize=size, markeredgecolor="white", markeredgewidth=1.0, label=label)
    slip_angle = np.degrees(np.arctan2(slip[1], slip[0])) % 360.0
    right.plot(slip_angle[::6], Deviation(slip, friction)[::6], marker, color=color, markersize=size, markeredgecolor="white", markeredgewidth=1.0, label=label)
left.set(title="Friction force/normal force", xlabel="Material direction 1", ylabel="Material direction 2", aspect="equal", ylim=(-0.34, 0.34), xlim=(-0.34, 0.34))
right.set(title="Angle from the slip to the friction force [degrees]", xlabel="Angle from the material direction 1 to the slip [degrees]", xlim=(0.0, 360.0), xticks=range(0, 361, 90))
left.legend(loc="center")
figure.tight_layout()
figure.savefig("../data/anisotropic_friction.png", dpi=200)
