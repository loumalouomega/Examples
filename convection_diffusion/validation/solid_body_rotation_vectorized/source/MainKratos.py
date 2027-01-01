import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_stage import VectorizedThermalStage

# Options of 'thermal_settings' in each run
METHODS = {
    "oss": {},
    "crosswind": {"discontinuity_capturing": True},
    "fct": {"fct": True}}


def InitialCondition(x, y):
    """Slotted cylinder, cone and smooth hump of radius 0.15 (Zalesak, 1979; LeVeque, 1996)."""
    distance = lambda x_0, y_0: np.hypot(x - x_0, y - y_0) / 0.15
    cylinder = (distance(0.5, 0.75) <= 1.0) & ((np.abs(x - 0.5) >= 0.025) | (y >= 0.85))
    cone = np.maximum(1.0 - distance(0.5, 0.25), 0.0)
    hump = 0.25 * (1.0 + np.cos(np.pi * np.minimum(distance(0.25, 0.5), 1.0)))
    return cylinder + cone + hump


class SolidBodyRotationAnalysis(VectorizedThermalStage):
    def Initialize(self):
        super().Initialize()
        self.X = np.array([[node.X, node.Y] for node in self.model_part.Nodes])
        self.T_0 = InitialCondition(*self.X.T)
        for node, value in zip(self.model_part.Nodes, self.T_0):
            node.SetSolutionStepValue(KM.TEMPERATURE, value)
        self.mass = 1.0 / cfd_utils.asnumpy(self.thermal.solver.inv_lumped_volume)
        self.connectivity = cfd_utils.asnumpy(self.thermal.solver.connectivity)
        self.minimum, self.maximum = np.inf, -np.inf

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.T = np.array([node.GetSolutionStepValue(KM.TEMPERATURE) for node in self.model_part.Nodes])
        self.minimum, self.maximum = min(self.minimum, self.T.min()), max(self.maximum, self.T.max())


if __name__ == "__main__":
    fields, lines = {}, ["# method minimum maximum L1_error L2_error relative_mass_change"]
    for name, options in METHODS.items():
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = KM.Parameters(parameter_file.read())
        for option, value in options.items():
            parameters["solver_settings"]["thermal_settings"][option].SetBool(value)
        simulation = SolidBodyRotationAnalysis(KM.Model(), parameters)
        simulation.Run()
        cfd_utils.reset() # The backend can only be configured once, unless it is reset

        # After a complete revolution the exact solution is the initial condition
        M, T, T_0 = simulation.mass, simulation.T, simulation.T_0
        lines.append(f"{name} {simulation.minimum:.4e} {simulation.maximum:.8f} {M @ abs(T - T_0):.5e} {np.sqrt(M @ (T - T_0)**2):.5e} {M @ T / (M @ T_0) - 1.0:.3e}")
        fields[name] = T
    with open("errors.dat", "w") as output_file:
        output_file.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    np.savez("final_fields.npz", X=simulation.X, connectivity=simulation.connectivity, exact=simulation.T_0, **fields)
