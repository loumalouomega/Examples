"""Compares the motion of the handle with a direct integration of the Euler equations. Run it after MainKratos.py (requires matplotlib)"""
import json
import numpy as np
import matplotlib.pyplot as plt

# Mass properties of the two boxes (crossbar and stem), without using the mesh
density = 7850.0
boxes = [(np.array([0.1, 0.02, 0.02]), np.array([0.0, 0.0, 0.0])), (np.array([0.02, 0.04, 0.02]), np.array([0.0, 0.03, 0.0]))]
masses = [density * size.prod() for size, _ in boxes]
center_of_mass = sum(mass * center for mass, (_, center) in zip(masses, boxes)) / sum(masses)
inertia = np.zeros((3, 3))
for mass, (size, center) in zip(masses, boxes):
    arm = center - center_of_mass
    inertia += mass * (np.diag((size @ size - size**2) / 12.0) + arm @ arm * np.eye(3) - np.outer(arm, arm))

def derivative(state):
    """Angular velocity in the axes of the body, and rotation matrix"""
    w, rotation = state[:3], state[3:].reshape(3, 3)
    skew = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    return np.concatenate([np.linalg.solve(inertia, -np.cross(w, inertia @ w)), (rotation @ skew).ravel()])

# Runge-Kutta of order 4
number_of_steps, step = 10000, 5.0e-4
states = [np.concatenate([[0.1, 10.0, 0.0], np.eye(3).ravel()])]
for _ in range(number_of_steps):
    state = states[-1]
    k1 = derivative(state)
    k2 = derivative(state + 0.5 * step * k1)
    k3 = derivative(state + 0.5 * step * k2)
    k4 = derivative(state + step * k3)
    states.append(state + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
states = np.array(states)
reference_time = step * np.arange(number_of_steps + 1)

# Vector from the centre of mass to the end of the stem
initial_arm = np.array([0.0, 0.05, 0.0]) - center_of_mass
reference_arm = states[:, 3:].reshape(-1, 3, 3) @ initial_arm
with open("handle_end_results.json") as results_file:
    results = json.load(results_file)
time = np.array(results.pop("TIME"))
node = next(iter(results.values()))
arm = initial_arm + np.array([node[f"DISPLACEMENT_{i}"] for i in "XYZ"]).T

length = np.linalg.norm(initial_arm)
error = arm - np.array([np.interp(time, reference_time, reference_arm[:, i]) for i in range(3)]).T
print(f"Largest error of the position of the end of the stem: {np.linalg.norm(error, axis=1).max() / length:.1e} of its arm")

figure, axes = plt.subplots(figsize=(7.5, 3.8))
axes.plot(time, arm[:, 1] / length, color="#257de0", linewidth=3.0, label="Kratos")
axes.plot(reference_time, reference_arm[:, 1] / length, color="#191919", linewidth=1.5, linestyle=(0, (4, 4)), label="Euler equations")
axes.set_xlim(0.0, 5.0)
axes.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
axes.set_xlabel("Time [s]")
axes.set_ylabel("Cosine of the angle")
axes.set_title("Angle between the stem and its initial direction", loc="left", color="#191919")
axes.grid(color="#e7e7e7", linewidth=0.8)
axes.set_axisbelow(True)
axes.spines[["top", "right"]].set_visible(False)
axes.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.45))
figure.tight_layout()
figure.savefig("stem_direction.png", dpi=150)
