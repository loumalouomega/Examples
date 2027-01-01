import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

T_0, P_0, T_HOT, T_COLD = 600.0, 101325.0, 960.0, 240.0
K_0 = 0.0418008454 # Conductivity at T_0


class LowMachCavityAnalysis(VectorizedCFDStage):
    """Writes the Nusselt numbers of both walls and the thermodynamic pressure to cavity.dat"""

    def Initialize(self):
        super().Initialize()
        self.walls = [[node.Id - 1 for node in self.model_part.GetSubModelPart(name).Nodes] for name in ("Left", "Right")]
        self.output_file = open("cavity.dat", "w")
        self.output_file.write("# time Nu_hot Nu_cold P/P_0\n")

    def _Get(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        reaction = self._Get(KM.REACTION_FLUX) # Heat that enters through each fixed node
        Nu_hot, Nu_cold = (sign * reaction[wall].sum() / (K_0 * (T_HOT - T_COLD)) for sign, wall in zip((1.0, -1.0), self.walls))
        self.output_file.write(f"{self.time:.6g} {Nu_hot:.6f} {Nu_cold:.6f} {float(self.gas.P) / P_0:.7f}\n")
        self.output_file.flush()

    def Finalize(self):
        super().Finalize()
        self.output_file.close()
        np.savez("final_fields.npz", X=np.array([[node.X, node.Y] for node in self.model_part.Nodes]), connectivity=cfd_utils.asnumpy(self.connectivity),
                 VELOCITY=np.stack([self._Get(KM.VELOCITY_X), self._Get(KM.VELOCITY_Y)], axis=1), TEMPERATURE=self._Get(KM.TEMPERATURE), PRESSURE=self._Get(KM.PRESSURE))


if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    LowMachCavityAnalysis(KM.Model(), parameters).Run()
