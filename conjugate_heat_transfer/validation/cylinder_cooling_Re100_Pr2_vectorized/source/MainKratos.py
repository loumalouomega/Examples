import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage


HEAT_SOURCE = 1000.0 # W/m^3, in the solid


class CylinderCoolingAnalysis(VectorizedCFDStage):
    """Writes the temperatures of the cylinder and a probe in its wake to cylinder.dat"""

    def Initialize(self):
        super().Initialize()
        self.X = np.array([[node.X, node.Y] for node in self.model_part.Nodes])
        connectivity = lambda name: np.array([[node.Id - 1 for node in g] for g in self.model_part.GetSubModelPart(name).Geometries])
        self.solid, self.interface = connectivity("Solid"), np.unique(connectivity("Interface"))
        self.conn = np.concatenate([connectivity("Fluid"), self.solid])
        x = self.X[self.conn]
        areas = 0.5 * np.abs(np.linalg.det(np.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]], axis=2)))
        self.solid_areas = areas[-len(self.solid):]

        # The source is nodal, so in the nodes of the interface it also acts on the adjacent fluid elements. The value of
        # these nodes is reduced with the part of their area that is solid. Otherwise the total power would be 5% higher
        nodal_area = lambda elements, element_areas: np.bincount(elements.ravel(), np.repeat(element_areas / 3.0, 3), len(self.X))
        source = HEAT_SOURCE * nodal_area(self.solid, self.solid_areas) / nodal_area(self.conn, areas)
        for node, value in zip(self.model_part.Nodes, source):
            node.SetSolutionStepValue(KM.HEAT_FLUX, value)

        self.probe = int(np.argmin(np.linalg.norm(self.X - [1.5, 1.0], axis=1)))
        self.output_file = open("cylinder.dat", "w")
        self.output_file.write("# time mean_solid_T max_solid_T mean_interface_T probe_v probe_T\n")

    def _Get(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        T = self._Get(KM.TEMPERATURE)
        mean_T = self.solid_areas @ T[self.solid].mean(axis=1) / self.solid_areas.sum()
        self.output_file.write(f"{self.time:.6g} {mean_T:.8g} {T[self.solid].max():.8g} {T[self.interface].mean():.8g} {self._Get(KM.VELOCITY_Y)[self.probe]:.8g} {T[self.probe]:.8g}\n")
        self.output_file.flush()

    def Finalize(self):
        super().Finalize()
        self.output_file.close()
        np.savez("final_fields.npz", X=self.X, connectivity=self.conn, VELOCITY=np.stack([self._Get(KM.VELOCITY_X), self._Get(KM.VELOCITY_Y)], axis=1), PRESSURE=self._Get(KM.PRESSURE), TEMPERATURE=self._Get(KM.TEMPERATURE))


if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    CylinderCoolingAnalysis(KM.Model(), parameters).Run()
