import os
import sys

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

from create_mesh import CreateMesh

# Turbulence model and dynamic subscales of each run. All of them include the OSS stabilization
MODELS = {
    "oss": ("none", False),
    "dynamic_oss": ("none", True),
    "smagorinsky": ("smagorinsky", False),
    "wale": ("wale", False),
    "vreman": ("vreman", False)}


class TaylorGreenAnalysis(VectorizedCFDStage):
    """Writes the mean kinetic energy and enstrophy to <model>.dat"""

    def __init__(self, model, parameters, name):
        super().__init__(model, parameters)
        self.output_filename = name + ".dat"

    def Initialize(self):
        super().Initialize()
        self.output_file = open(self.output_filename, "w")
        self.output_file.write("# time kinetic_energy enstrophy\n")
        self._WriteValues()

    def _WriteValues(self):
        self.v_adaptor.CollectData()
        v = cfd_utils.xp.asarray(self.v_adaptor.data.reshape((-1, 3)), dtype=cfd_utils.PRECISION)
        grad_v = self.cfd_utils.ComputeElementalGradient(self.DN, self.ElemData(v, self.connectivity, out=self.v_el))
        volume = float(self.elemental_volumes.sum())
        energy = 0.5 * float(self.M @ (v**2).sum(axis=1)) / volume
        vorticity_2 = sum((grad_v[:, i, j] - grad_v[:, j, i])**2 for i, j in ((2, 1), (0, 2), (1, 0)))
        enstrophy = 0.5 * float(self.elemental_volumes @ vorticity_2) / volume
        self.output_file.write(f"{self.time:.6g} {energy:.8f} {enstrophy:.8f}\n")
        self.output_file.flush()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self._WriteValues()

    def Finalize(self):
        super().Finalize()
        self.output_file.close()


if __name__ == "__main__":
    # The models to run can be given as arguments
    for name in sys.argv[1:] or MODELS:
        if not os.path.exists("taylor_green.mdpa"):
            CreateMesh()
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = KM.Parameters(parameter_file.read())
        turbulence_model, dynamic_subscales = MODELS[name]
        parameters["solver_settings"]["viscosity_settings"]["turbulence_model"].SetString(turbulence_model)
        parameters["solver_settings"]["dynamic_subscales"].SetBool(dynamic_subscales)
        TaylorGreenAnalysis(KM.Model(), parameters, name).Run()
        cfd_utils.reset() # The backend can only be configured once, unless it is reset
