import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

MAXIMUM_VISCOSITIES = (20.0, 40.0, 80.0) # Relative to the plastic viscosity
YIELD_STRESS = 4.555


def ExactVelocity(r, maximum_viscosity=np.inf):
    """
    Tangential velocity of a Bingham fluid (plastic viscosity 1) with unit velocity in the inner cylinder (r = 1).

    The stress is tau_i/r^2. With a maximum viscosity the material below the yield stress is a very viscous fluid
    instead of a solid. Returns also the radius where the stress is equal to the yield stress.
    """
    radii = np.linspace(1.0, 2.0, 20001)

    def omega(tau_i): # Integral of shear_rate/r between each radius and the outer wall
        stress = tau_i / radii**2
        integrand = np.maximum(stress - YIELD_STRESS, stress / maximum_viscosity) / radii
        cumulative = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(radii))])
        return cumulative[-1] - cumulative

    low, high = 0.0, 100.0
    for _ in range(60): # Bisection of omega(1) = 1
        tau_i = 0.5 * (low + high)
        low, high = (tau_i, high) if omega(tau_i)[0] < 1.0 else (low, tau_i)
    return r * np.interp(r, radii, omega(tau_i)), np.sqrt(tau_i / YIELD_STRESS)


class CouetteAnalysis(VectorizedCFDStage):
    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        v = np.array([[node.GetSolutionStepValue(KM.VELOCITY_X), node.GetSolutionStepValue(KM.VELOCITY_Y)] for node in self.model_part.Nodes])
        self.change = np.abs(v - getattr(self, "v", 0.0)).max() / self.dt
        self.v = v


if __name__ == "__main__":
    fields, lines = {}, ["# maximum_viscosity error_ideal_model error_capped_model max|dv/dt|"]
    for maximum_viscosity in MAXIMUM_VISCOSITIES:
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = KM.Parameters(parameter_file.read())
        parameters["solver_settings"]["viscosity_settings"]["rheology"]["maximum_viscosity"].SetDouble(maximum_viscosity)
        simulation = CouetteAnalysis(KM.Model(), parameters)
        simulation.Run()

        X = np.array([[node.X, node.Y] for node in simulation.model_part.Nodes])
        r = np.linalg.norm(X, axis=1)
        v_theta = (X[:, 0] * simulation.v[:, 1] - X[:, 1] * simulation.v[:, 0]) / r
        errors = [np.abs(v_theta - ExactVelocity(r, limit)[0]).max() for limit in (np.inf, maximum_viscosity)]
        lines.append(f"{maximum_viscosity:g} {errors[0]:.5f} {errors[1]:.5f} {simulation.change:.2e}")
        fields[f"v_{maximum_viscosity:g}"] = v_theta
        fields[f"mu_{maximum_viscosity:g}"] = cfd_utils.asnumpy(simulation.mu_el)
        fields["connectivity"] = cfd_utils.asnumpy(simulation.connectivity)
        cfd_utils.reset() # The backend can only be configured once, unless it is reset
    lines.append(f"# Yield radius: {ExactVelocity(1.0)[1]:.5f}")
    with open("errors.dat", "w") as output_file:
        output_file.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    np.savez("final_fields.npz", X=X, **fields)
