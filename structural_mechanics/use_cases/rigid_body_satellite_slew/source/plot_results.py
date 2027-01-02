"""Plots the attitude of the hub and the deflection of the panels. Run it after MainKratos.py (requires matplotlib)"""
import json
import numpy as np
import matplotlib.pyplot as plt

with open("reference_node_results.json") as results_file:
    results = json.load(results_file)
time = np.array(results.pop("TIME"))
hub = next(iter(results.values()))
with open("panel_tips_results.json") as results_file:
    panel_tip = json.load(results_file)["NODE_173"]
rotation = np.array(hub["ROTATION_X"])

# Solution if the panels were also rigid. The torque is T sin(2 pi t / 8) during 8 s
torque, duration, half_width, tip = 136.58, 8.0, 0.5, 4.5
inertia = 400.0 / 6.0 + 2.0 * 2700.0 * 0.005 * (tip**3 - half_width**3) / 3.0
t = np.minimum(time, duration)
rigid_rotation = torque / inertia * duration / (2.0 * np.pi) * (t - duration / (2.0 * np.pi) * np.sin(2.0 * np.pi * t / duration))

# Displacement of the tip of the panel at y > 0, normal to the plane z = 0 of the hub
y = tip + np.array(panel_tip["DISPLACEMENT_Y"])
z = np.array(panel_tip["DISPLACEMENT_Z"])
deflection = z * np.cos(rotation) - y * np.sin(rotation)
vibration = rotation[time > duration]
print(f"Mean attitude after the manoeuvre: {np.degrees(vibration.mean()):.2f}°, from {np.degrees(vibration.min()):.2f}° to {np.degrees(vibration.max()):.2f}°")
print(f"Largest deflection: {np.abs(deflection).max():.3f} m")

figure, (top, bottom) = plt.subplots(2, 1, figsize=(7.5, 5.8), sharex=True)
top.plot(time, np.degrees(rigid_rotation), color="#666666", linewidth=1.5, linestyle=(0, (6, 4)), label="All rigid (exact)")
top.plot(time, np.degrees(rotation), color="#257de0", linewidth=2.0, label="Flexible panels (Kratos)")
top.set_yticks([0, 30, 60, 90])
top.set_title("Rotation of the hub [°]", loc="left", color="#191919")
top.legend(frameon=False, loc="lower right")
bottom.plot(time, deflection, color="#257de0", linewidth=2.0)
bottom.set_title("Deflection of the tip of a panel, relative to the hub [m]", loc="left", color="#191919")
bottom.set_xlabel("Time [s]")
bottom.set_xlim(0.0, 14.0)
for axes in (top, bottom):
    axes.grid(color="#e7e7e7", linewidth=0.8)
    axes.set_axisbelow(True)
    axes.spines[["top", "right"]].set_visible(False)
figure.tight_layout()
figure.savefig("satellite_slew.png", dpi=150)
