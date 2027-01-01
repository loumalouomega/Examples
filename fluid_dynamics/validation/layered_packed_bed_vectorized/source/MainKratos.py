import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

MU, RHO, C_F, PERMEABILITIES = 0.01, 1.0, 0.5, (0.01, 0.0025)


def ExactBedFlow():
    """Velocities of both layers with the same pressure gradient G = mu/K·u + rho·C_F·u^2/sqrt(K) and mean velocity 1."""
    def velocity(G, K):
        a, b = RHO * C_F / np.sqrt(K), MU / K
        return (np.sqrt(b**2 + 4.0 * a * G) - b) / (2.0 * a)
    low, high = 0.0, 1.0e3
    for _ in range(100):
        G = 0.5 * (low + high)
        low, high = (G, high) if sum(velocity(G, K) for K in PERMEABILITIES) < 2.0 else (low, G)
    return G, [velocity(G, K) for K in PERMEABILITIES]


class PackedBedAnalysis(VectorizedCFDStage):
    """Writes the flow-weighted values in the outlet to outlet.dat"""

    def Initialize(self):
        super().Initialize()
        self.X = np.array([[node.X, node.Y] for node in self.model_part.Nodes])
        outlet = self.X[:, 0] > 5.0 - 1.0e-6
        self.outlet = np.where(outlet)[0][np.argsort(self.X[outlet, 1])]
        self.residence_time = 0.0
        self.output_file = open("outlet.dat", "w")
        self.output_file.write("# time T scalar mean_residence_time\n")

    def _Get(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        y, u, T, c = (values[self.outlet] for values in (self.X[:, 1], self._Get(KM.VELOCITY_X), self._Get(KM.TEMPERATURE), self._Get(KM.MIXTURE_FRACTION)))
        flow = np.trapezoid(u, y)
        T_out, c_out = np.trapezoid(u * T, y) / flow, np.trapezoid(u * c, y) / flow
        self.residence_time += self.dt * (1.0 - c_out)
        self.output_file.write(f"{self.time:.6g} {T_out:.6f} {c_out:.6f} {self.residence_time:.6f}\n")
        self.output_file.flush()

    def Finalize(self):
        super().Finalize()
        self.output_file.close()
        u, p, T = self._Get(KM.VELOCITY_X), self._Get(KM.PRESSURE), self._Get(KM.TEMPERATURE)
        G, velocities = ExactBedFlow()
        column = lambda x: np.abs(self.X[:, 0] - x) < 1.0e-6
        lines = ["# quantity computed exact",
            f"pressure_gradient {(p[column(2.0)].mean() - p[column(3.0)].mean()):.5f} {G:.5f}"]
        for name, y, exact in (("u_upper", 0.75, velocities[0]), ("u_lower", 0.25, velocities[1])):
            lines.append(f"{name} {u[column(2.5) & (np.abs(self.X[:, 1] - y) < 1.0e-6)][0]:.5f} {exact:.5f}")
        heat = float(cfd_utils.asnumpy(self.M) @ self._Get(KM.HEAT_FLUX)) # rho·cp and the flow rate are 1
        with open("outlet.dat") as output_file:
            T_out, _, residence_time = map(float, output_file.readlines()[-1].split()[1:])
        lines += [f"outlet_temperature {T_out:.5f} {heat:.5f}", f"mean_residence_time {residence_time:.5f} 5.00000"]
        with open("results.dat", "w") as output_file:
            output_file.write("\n".join(lines) + "\n")
        print("\n".join(lines))
        np.savez("final_fields.npz", X=self.X, connectivity=cfd_utils.asnumpy(self.connectivity), VELOCITY_X=u, PRESSURE=p, TEMPERATURE=T, MIXTURE_FRACTION=self._Get(KM.MIXTURE_FRACTION))


if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    PackedBedAnalysis(KM.Model(), parameters).Run()
