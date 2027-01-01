import os

import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

from create_mesh import CreateMesh

T_INLET, POWER = 300.0, 2500.0 * 0.020 * 0.003 # Heat of the chip in the cell (W)


class HeatSinkAnalysis(VectorizedCFDStage):
    """Writes the maximum temperature, the thermal resistance and the heat that leaves through the outlet to heat_sink.dat"""

    def Initialize(self):
        super().Initialize()
        self.X = np.array([[node.X, node.Y, node.Z] for node in self.model_part.Nodes])
        self.outlet = np.array([[node.Id - 1 for node in g] for g in self.model_part.GetSubModelPart("Outlet").Geometries])
        self.outlet_areas = np.array([g.DomainSize() for g in self.model_part.GetSubModelPart("Outlet").Geometries])
        properties = self.model_part.GetProperties(1)
        self.rho_cp = properties[KM.DENSITY] * properties[KM.SPECIFIC_HEAT]
        self.output_file = open("heat_sink.dat", "w")
        self.output_file.write("# time maximum_T thermal_resistance outlet_heat/power pressure_drop\n")

    def _Get(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        T, u, p = self._Get(KM.TEMPERATURE), self._Get(KM.VELOCITY_X)[self.outlet], self._Get(KM.PRESSURE)
        mass = (np.ones((3, 3)) + np.eye(3)) / 12.0
        heat = self.rho_cp * self.outlet_areas @ np.einsum("en,nm,em->e", u, mass, T[self.outlet] - T_INLET)
        inlet = self.X[:, 0] < 1.0e-9
        self.output_file.write(f"{self.time:.6g} {T.max():.5f} {(T.max() - T_INLET) / POWER:.5f} {heat / POWER:.5f} {p[inlet].mean():.6f}\n")
        self.output_file.flush()

    def Finalize(self):
        super().Finalize()
        self.output_file.close()
        np.savez("final_fields.npz", X=self.X, TEMPERATURE=self._Get(KM.TEMPERATURE), PRESSURE=self._Get(KM.PRESSURE),
                 VELOCITY=np.stack([self._Get(v) for v in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z)], axis=1))


if __name__ == "__main__":
    if not os.path.exists("heat_sink.mdpa"):
        CreateMesh()
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    HeatSinkAnalysis(KM.Model(), parameters).Run()
