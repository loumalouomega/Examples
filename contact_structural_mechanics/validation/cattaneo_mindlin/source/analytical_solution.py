"""Analytical solution of the contact between a cylinder and a half-plane of the same material, in plane strain

- Normal problem: Hertz. The materials are equal, so it is not coupled with the tangential one
- Tangential problem, with constant normal force: Cattaneo (1938) and Mindlin (1949). With cyclic loads: Mindlin and Deresiewicz (1953)
"""
import numpy as np

def ContactHalfWidth(P, radius, young_modulus, poisson_ratio):
    E_star = 0.5 * young_modulus / (1.0 - poisson_ratio**2)
    return np.sqrt(4.0 * P * radius / (np.pi * E_star))

def _Ellipse(x, c):
    return np.sqrt(np.maximum(0.0, 1.0 - (x / c)**2)) if c > 0.0 else np.zeros_like(x)

def NormalPressure(x, P, a):
    return 2.0 * P / (np.pi * a) * _Ellipse(x, a)

def TangentTraction(x, P, a, mu, Q, Q_reversal = None):
    """Traction for the force Q. Q_reversal is the force at the last change of the direction of the load, after a monotonic load

    The traction is q = mu * p outside of the stick zone |x| < c
    """
    p0 = 2.0 * P / (np.pi * a)
    def Monotonic(force, factor):
        c = a * np.sqrt(max(0.0, 1.0 - abs(force) / (factor * mu * P)))
        return np.sign(force) * factor * mu * p0 * (_Ellipse(x, a) - c / a * _Ellipse(x, c))
    if Q_reversal is None:
        return Monotonic(Q, 1.0)
    return Monotonic(Q_reversal, 1.0) + Monotonic(Q - Q_reversal, 2.0)
