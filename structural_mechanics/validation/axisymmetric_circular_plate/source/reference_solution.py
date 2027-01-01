"""Deflection of a clamped circular plate with a uniform pressure and an edge that can't move in the radial direction"""
import numpy as np


def KirchhoffPlate(pressure, radius, thickness, young_modulus, poisson_ratio):
    """Deflection of the center for small deflections"""
    return pressure * radius**4 * 12.0 * (1.0 - poisson_ratio**2) / (64.0 * young_modulus * thickness**3)


def VonKarmanPlate(pressure, radius, thickness, young_modulus, poisson_ratio, divisions = 200):
    """Deflection of the center for large deflections

    The equations of von Karman are solved with finite differences and the Newton method. The unknowns are the slope
    f = dw/dr and the membrane force s = r N_r. With L(y) = y'' + y'/r - y/r^2, the equations are:
        D L(f) = s f / r + q r / 2      f(0) = f(a) = 0
        L(s) = -E h f^2 / (2 r)         s(0) = 0, s'(a) = nu s(a) / a
    They are solved in a dimensionless form: r/a, f a/h and s a/D
    """
    load = 12.0 * (1.0 - poisson_ratio**2) * pressure * radius**4 / (young_modulus * thickness**4)
    membrane = 6.0 * (1.0 - poisson_ratio**2)

    n = divisions
    h = 1.0 / n
    r = np.linspace(h, 1.0, n) # Without the center, where both unknowns are zero
    operator = np.zeros((n, n))
    for i in range(n - 1):
        operator[i, i] = -2.0 / h**2 - 1.0 / r[i]**2
        operator[i, i + 1] = 1.0 / h**2 + 0.5 / (h * r[i])
        if i > 0:
            operator[i, i - 1] = 1.0 / h**2 - 0.5 / (h * r[i])

    slope_operator, force_operator = operator.copy(), operator.copy()
    slope_operator[-1, -1] = 1.0
    # Second order one-sided derivative in the edge
    force_operator[-1, -3:] = np.array([0.5, -2.0, 1.5]) / h
    force_operator[-1, -1] -= poisson_ratio
    interior = np.append(np.ones(n - 1), 0.0)

    f, s = np.zeros(n), np.zeros(n)
    for _ in range(100):
        residual = np.concatenate((slope_operator @ f - interior * (s * f / r + 0.5 * load * r), force_operator @ s + interior * membrane * f**2 / r))
        jacobian = np.block([[slope_operator - np.diag(interior * s / r), -np.diag(interior * f / r)],
                             [np.diag(interior * 2.0 * membrane * f / r), force_operator]])
        update = np.linalg.solve(jacobian, residual)
        f -= update[:n]
        s -= update[n:]
        if np.max(np.abs(update)) < 1.0e-10 * np.max(np.abs(f)):
            # The deflection is the integral of the slope, with the trapezoidal rule
            return -thickness * h * (np.sum(f) - 0.5 * f[-1])
    raise RuntimeError("The reference solution has not converged")
