import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

"""
Plots the stop of the rail with a constant friction coefficient and with one which decreases with the temperature, and
compares the first one with the analytical solution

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

MASS = 3000.0
INITIAL_VELOCITY = 10.0

figure, (velocity, friction, temperature) = plt.subplots(1, 3, figsize=(12.0, 3.8))
for name, color in zip(("Coulomb", "ThermalCoulomb"), COLORS):
    results = Load("evolution_{}.csv".format(name))
    time = results["time"] * 1.0e3
    print("{:15s} stopped in {:.4f} s and {:.4f} m, heat/kinetic energy {:.4f}".format(name, results["time"][-1], results["distance"][-1], results["heat"][-1]/(0.5 * MASS * INITIAL_VELOCITY**2)))
    velocity.plot(time, results["velocity"], color=color, label=name)
    friction.plot(time, results["friction_force"]/results["normal_force"], color=color)
    temperature.plot(time, results["pad_mean_temperature"], color=color)
    if name == "Coulomb":
        deceleration = 0.4 * results["normal_force"][-1]/MASS
        print("{:15s} stopped in {:.4f} s and {:.4f} m".format("Analytical", INITIAL_VELOCITY/deceleration, 0.5 * INITIAL_VELOCITY**2/deceleration))
        points = np.linspace(0.0, INITIAL_VELOCITY/deceleration, 9)
        velocity.plot(points * 1.0e3, INITIAL_VELOCITY - deceleration * points, "o", color=SECONDARY, markersize=6, markeredgecolor="white", markeredgewidth=1.0, label="Analytical (Coulomb)")
velocity.set(title="Velocity of the rail [m/s]", ylim=(0.0, None))
friction.set(title="Friction force/normal force", ylim=(0.0, 0.45))
temperature.set(title="Mean temperature of the pad surface [°C]", ylim=(0.0, None))
for axis in (velocity, friction, temperature):
    axis.set(xlabel="Time [ms]", xlim=(0.0, None))
velocity.legend()
figure.tight_layout()
figure.savefig("../data/thermal_brake.png", dpi=200)

# The temperatures, with the elements of the mesh
field = Load("temperature_ThermalCoulomb.csv")
with open("thermal_brake.mdpa", 'r') as mdpa:
    lines = mdpa.read().split("Begin Elements TotalLagrangianElement2D3N\n")[1].split("End Elements")[0].splitlines()
triangles = np.array([line.split()[2:5] for line in lines if line.strip()], dtype=int) - 1
figure, axis = plt.subplots(figsize=(9.0, 3.2))
levels = np.linspace(20.0, field["temperature"].max(), 15)
contour = axis.tricontourf(field["x"] * 1.0e3, field["y"] * 1.0e3, triangles, field["temperature"], levels=levels, extend="min", cmap=LinearSegmentedColormap.from_list("heat", ["#fdeee5", "#f47230", "#7a2c05"]))
axis.set(title="Temperature with ThermalCoulomb after 40 ms [°C]", xlabel="x [mm]", ylabel="y [mm]", xlim=(-60.0, 160.0))
axis.grid(False)
figure.colorbar(contour, ax=axis, format="%.0f")
figure.tight_layout()
figure.savefig("../data/temperature.png", dpi=200)
