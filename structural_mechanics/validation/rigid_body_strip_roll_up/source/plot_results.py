"""Compares the path of the end of the strip with the exact solution. Run it after MainKratos.py (requires matplotlib)"""
import json
import numpy as np
import matplotlib.pyplot as plt

length = 10.0

with open("strip_end_results.json") as results_file:
    results = json.load(results_file)
time = np.array(results.pop("TIME"))
node = next(iter(results.values()))
x = length + np.array(node["DISPLACEMENT_X"])
z = np.array(node["DISPLACEMENT_Z"])

def exact_position(time):
    angle = 1.5 * np.pi * time # M L / (E I)
    return length * np.sin(angle) / angle, length * (1.0 - np.cos(angle)) / angle

exact_x, exact_z = exact_position(time)
print(f"Largest error of the position: {np.hypot(x - exact_x, z - exact_z).max() / length:.1e} L")
print(f"Largest error of the rotation: {np.abs(np.array(node['ROTATION_Y']) + 1.5 * np.pi * time).max():.1e} rad")

figure, axes = plt.subplots(figsize=(6.5, 5.0))
axes.plot(*exact_position(np.linspace(1e-6, 1.0, 400)), color="#666666", linewidth=1.5, linestyle=(0, (6, 4)), label="Exact solution")
axes.plot(x[1::2], z[1::2], "o", color="#257de0", markersize=8, markeredgecolor="white", markeredgewidth=1.5, label="Kratos")
for i in (9, 24, 49):
    axes.annotate(f"{270.0 * time[i]:.0f}°", (x[i], z[i]), xytext=(10, 6), textcoords="offset points", color="#191919")
axes.set_aspect("equal")
axes.set_xlim(-3.5, 11.5)
axes.set_ylim(-0.4, 8.5)
axes.set_xlabel("x [m]")
axes.set_ylabel("z [m]")
axes.set_title("Path of the end of the strip and its rotation", loc="left", color="#191919")
axes.grid(color="#e7e7e7", linewidth=0.8)
axes.set_axisbelow(True)
axes.spines[["top", "right"]].set_visible(False)
axes.legend(frameon=False, loc="upper right")
figure.tight_layout()
figure.savefig("strip_end_path.png", dpi=150)
