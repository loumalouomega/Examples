"""Radial solution of a thick-walled cylinder of Saint Venant-Kirchhoff material in finite strains (plane strain)

The equilibrium in the reference configuration is d(R P_rR)/dR = P_tT, with P_rR = -p r/R in the inner surface
(follower pressure) and P_rR = 0 in the outer one. It is solved with the shooting method, so it doesn't depend on
the finite element solution.
"""
import numpy as np


def ThickCylinder(pressure, inner_radius, outer_radius, young_modulus, poisson_ratio, steps = 200):
    """Returns the initial radius, the displacement, and the radial and hoop second Piola-Kirchhoff stresses"""
    lame = young_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio))
    mu = young_modulus / (2.0 * (1.0 + poisson_ratio))

    def RadialStretch(traction, hoop_stretch):
        """Radial stretch for a given first Piola-Kirchhoff stress P_rR"""
        hoop_strain = 0.5 * (hoop_stretch**2 - 1.0)
        stretch = 1.0
        for _ in range(50):
            second_piola = lame * hoop_strain + (lame + 2.0 * mu) * 0.5 * (stretch**2 - 1.0)
            update = (stretch * second_piola - traction) / (second_piola + (lame + 2.0 * mu) * stretch**2)
            stretch -= update
            if abs(update) < 1.0e-14:
                break
        return stretch

    def HoopPiola(radial_stretch, hoop_stretch):
        return hoop_stretch * (lame * 0.5 * (radial_stretch**2 - 1.0) + (lame + 2.0 * mu) * 0.5 * (hoop_stretch**2 - 1.0))

    def Derivative(initial_radius, state): # The state is [r, R P_rR]
        hoop_stretch = state[0] / initial_radius
        radial_stretch = RadialStretch(state[1] / initial_radius, hoop_stretch)
        return np.array([radial_stretch, HoopPiola(radial_stretch, hoop_stretch)])

    radius = np.linspace(inner_radius, outer_radius, steps + 1)
    h = radius[1] - radius[0]

    def Integrate(current_inner_radius): # Fourth order Runge-Kutta
        states = [np.array([current_inner_radius, -pressure * current_inner_radius])]
        for r in radius[:-1]:
            k1 = Derivative(r, states[-1])
            k2 = Derivative(r + 0.5 * h, states[-1] + 0.5 * h * k1)
            k3 = Derivative(r + 0.5 * h, states[-1] + 0.5 * h * k2)
            k4 = Derivative(r + h, states[-1] + h * k3)
            states.append(states[-1] + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
        return np.array(states)

    # Secant method, to get a free outer surface. It starts from the Lame solution
    a, b = inner_radius, outer_radius
    guess = pressure * a**2 * (1.0 + poisson_ratio) / (young_modulus * (b**2 - a**2)) * ((1.0 - 2.0 * poisson_ratio) * a + b**2 / a)
    x0, x1 = a + guess, a + 1.1 * guess
    f0, f1 = Integrate(x0)[-1, 1], Integrate(x1)[-1, 1]
    for _ in range(50):
        x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
        states = Integrate(x1)
        f1 = states[-1, 1]
        if abs(f1) < 1.0e-10 * pressure:
            break
    else:
        raise RuntimeError("The reference solution has not converged")

    hoop_stretch = states[:, 0] / radius
    radial_piola = states[:, 1] / radius
    radial_stretch = np.array([RadialStretch(p, s) for p, s in zip(radial_piola, hoop_stretch)])
    return radius, states[:, 0] - radius, radial_piola / radial_stretch, HoopPiola(radial_stretch, hoop_stretch) / hoop_stretch
