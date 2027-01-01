import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

"""
Compares the cases with the analytical friction coefficients, and with the block considered as a rigid body, whose
equations are integrated with SciPy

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

NORMAL_FORCE = 1.0e5
MASS = 78500.0 * 0.1 * 0.02

def Report(name, time, force, reference_time, reference_force, start):
    error = (force - np.interp(time, reference_time, reference_force))[time > start]
    print("{:26s} maximum force {:.0f} N (reference {:.0f} N), error rms {:.0f} N, maximum {:.0f} N".format(name, force[time > start].max(), reference_force[reference_time > start].max(), np.sqrt(np.mean(error**2)), np.abs(error).max()))

# The friction coefficient as a function of the velocity
coefficients = {
    "curve_static_dynamic" : ("StaticDynamicCoulomb", lambda v, p: p["DYNAMIC_FRICTION_COEFFICIENT"] + (p["STATIC_FRICTION_COEFFICIENT"] - p["DYNAMIC_FRICTION_COEFFICIENT"]) * np.exp(-p["FRICTION_DECAY_COEFFICIENT"] * v)),
    "curve_stribeck"       : ("Stribeck", lambda v, p: p["DYNAMIC_FRICTION_COEFFICIENT"] + (p["STATIC_FRICTION_COEFFICIENT"] - p["DYNAMIC_FRICTION_COEFFICIENT"]) * np.exp(-(v/p["STRIBECK_VELOCITY"])**2) + p["VISCOUS_FRICTION_COEFFICIENT"] * v),
    "curve_lugre"          : ("LuGre", lambda v, p: p["DYNAMIC_FRICTION_COEFFICIENT"] + (p["STATIC_FRICTION_COEFFICIENT"] - p["DYNAMIC_FRICTION_COEFFICIENT"]) * np.exp(-(v/p["STRIBECK_VELOCITY"])**2))
}
figure, axes = plt.subplots(1, 3, figsize=(10.0, 3.4), sharey=True)
for axis, (name, (title, coefficient)) in zip(axes, coefficients.items()):
    results = Load(name + ".csv")
    velocity = np.diff(results["slip"])/np.diff(results["time"])
    mu = (results["friction_force"]/results["normal_force"])[1:]
    reference = coefficient(velocity, cases[name]["parameters"])
    sliding = velocity > 2.0e-2
    print("{:26s} maximum error of the friction coefficient above 0.02 m/s {:.1e}".format(name, np.abs(mu/reference - 1.0)[sliding].max()))
    v = np.geomspace(5.0e-3, 1.2, 300)
    axis.semilogx(v, coefficient(v, cases[name]["parameters"]), color=SECONDARY, label="Analytical")
    shown = np.flatnonzero(velocity > 5.0e-3)[::7]
    axis.semilogx(velocity[shown], mu[shown], "o", color=COLORS[0], markersize=6, markeredgecolor="white", markeredgewidth=1.0, label="Kratos")
    axis.set(title=title, xlabel="Slip velocity [m/s]", ylim=(0.0, 0.45))
axes[0].set_ylabel("Friction coefficient")
axes[0].legend()
figure.tight_layout()
figure.savefig("../data/friction_velocity.png", dpi=200)

def IntegrateRateAndState(case):
    p, k = case["parameters"], case["spring_stiffness"]
    a, b, v0, critical_slip, minimum_velocity = (p[name] for name in ("RATE_STATE_DIRECT_EFFECT", "RATE_STATE_EVOLUTION_EFFECT", "REFERENCE_SLIP_VELOCITY", "FRICTION_CRITICAL_SLIP", "MINIMUM_SLIP_VELOCITY"))
    intervals = ((0.0, 10.0, 0.0, 2.94e-5), (10.0, 100.0, 2.94e-4, 1.0e-6), (100.0, 130.0, 3.84e-4, 1.0e-5), (130.0, 200.0, 6.84e-4, 1.0e-6))
    times, forces, state = [], [], [0.0, critical_slip/v0]
    for start, end, displacement, velocity in intervals:
        force = lambda t, slip: k * (displacement + velocity * (t - start) - slip)
        def Rates(t, y):
            exponent = (p["FRICTION_COEFFICIENT"] + b * np.log(v0 * y[1]/critical_slip))/a
            v = 2.0 * v0 * np.sinh(force(t, y[0])/NORMAL_FORCE/a) * np.exp(-exponent)
            return [max(v, 0.0), 1.0 - max(v, minimum_velocity) * y[1]/critical_slip]
        solution = solve_ivp(Rates, (start, end), state, method="LSODA", rtol=1.0e-9, atol=[1.0e-14, 1.0e-9], t_eval=np.linspace(start, end, 2001), max_step=0.05)
        times.append(solution.t)
        forces.append(force(solution.t, solution.y[0]))
        state = solution.y[:, -1]
    return np.concatenate(times), np.concatenate(forces)

results = Load("rate_and_state.csv")
time, force = IntegrateRateAndState(cases["rate_and_state"])
Report("rate_and_state", results["time"], results["spring_force"], time, force, 20.0)
figure, axis = plt.subplots(figsize=(8.0, 3.8))
axis.plot(time, force/1.0e3, color=SECONDARY, label="Rigid block")
axis.plot(results["time"], results["spring_force"]/1.0e3, "--", color=COLORS[0], label="Kratos")
axis.set(title="RateAndState: velocity steps", xlabel="Time [s]", ylabel="Spring force [kN]", xlim=(60.0, 200.0), ylim=(57.0, 63.0))
for start, text in ((62.0, "1 µm/s"), (102.0, "10 µm/s"), (142.0, "1 µm/s")):
    axis.text(start, 57.2, text, color=SECONDARY)
for start in (100.0, 130.0):
    axis.axvline(start, color="#c2c2c2", linewidth=1.0)
axis.legend()
figure.tight_layout()
figure.savefig("../data/rate_and_state.png", dpi=200)

def LoadingPoint(t):
    return 0.1 * max(t - 0.01, 0.0)

def IntegrateLuGre(case):
    p, k = case["parameters"], case["spring_stiffness"]
    def Rates(t, y):
        slip, v, bristle = y
        g = p["DYNAMIC_FRICTION_COEFFICIENT"] + (p["STATIC_FRICTION_COEFFICIENT"] - p["DYNAMIC_FRICTION_COEFFICIENT"]) * np.exp(-(v/p["STRIBECK_VELOCITY"])**2)
        bristle_rate = v - p["BRISTLE_STIFFNESS"] * abs(v)/g * bristle
        return [v, (k * (LoadingPoint(t) - slip) - NORMAL_FORCE * (p["BRISTLE_STIFFNESS"] * bristle + p["BRISTLE_DAMPING"] * bristle_rate))/MASS, bristle_rate]
    solution = solve_ivp(Rates, (0.0, case["end_time"]), [0.0, 0.0, 0.0], method="LSODA", rtol=1.0e-8, atol=1.0e-12, t_eval=np.linspace(0.0, case["end_time"], 4001), max_step=1.0e-4)
    return solution.t, k * (np.array([LoadingPoint(t) for t in solution.t]) - solution.y[0])

def IntegrateStaticDynamic(case):
    """The block alternates between stick, until the spring reaches the static threshold, and slip, until it stops"""
    p, k = case["parameters"], case["spring_stiffness"]
    static_mu, dynamic_mu, decay = (p[name] for name in ("STATIC_FRICTION_COEFFICIENT", "DYNAMIC_FRICTION_COEFFICIENT", "FRICTION_DECAY_COEFFICIENT"))
    def Rates(t, y):
        return [y[1], (k * (LoadingPoint(t) - y[0]) - NORMAL_FORCE * (dynamic_mu + (static_mu - dynamic_mu) * np.exp(-decay * abs(y[1]))))/MASS]
    stops = lambda t, y: y[1]
    stops.terminal, stops.direction = True, -1
    times, slips, t, slip = [], [], 0.0, 0.0
    while t < case["end_time"]:
        slip_start = 0.01 + (slip + static_mu * NORMAL_FORCE/k)/0.1
        times.append(np.linspace(t, min(slip_start, case["end_time"]), 200))
        slips.append(np.full(200, slip))
        if slip_start >= case["end_time"]:
            break
        solution = solve_ivp(Rates, (slip_start, case["end_time"]), [slip, 1.0e-9], rtol=1.0e-9, atol=1.0e-12, events=stops, max_step=1.0e-4)
        times.append(solution.t)
        slips.append(solution.y[0])
        t, slip = solution.t[-1], solution.y[0, -1]
    times, slips = np.concatenate(times), np.concatenate(slips)
    return times, k * (np.array([LoadingPoint(t) for t in times]) - slips)

figure, axes = plt.subplots(2, 1, figsize=(8.0, 5.6), sharex=True, sharey=True)
for axis, name, title, integrate in zip(axes, ("stick_slip_static_dynamic", "stick_slip_lugre"), ("StaticDynamicCoulomb", "LuGre"), (IntegrateStaticDynamic, IntegrateLuGre)):
    results = Load(name + ".csv")
    time, force = integrate(cases[name])
    Report(name, results["time"], results["spring_force"], time, force, 0.01)
    axis.plot(time, force/1.0e3, color=SECONDARY, label="Rigid block")
    axis.plot(results["time"], results["spring_force"]/1.0e3, "--", color=COLORS[0], label="Kratos")
    axis.set(title=title, ylabel="Spring force [kN]", xlim=(0.0, 0.4), ylim=(-3.0, 55.0))
axes[1].set_xlabel("Time [s]")
axes[0].legend(loc="upper right", ncols=2)
figure.tight_layout()
figure.savefig("../data/stick_slip.png", dpi=200)
