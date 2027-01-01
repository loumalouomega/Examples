import numpy as np

import KratosMultiphysics as KM
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage


class CylinderAnalysis(VectorizedCFDStage):
    """Writes the force on the cylinder, a velocity probe in its wake and the range of the scalars to cylinder.dat"""

    def Initialize(self):
        super().Initialize()
        self.X = np.array([[node.X, node.Y] for node in self.model_part.Nodes])
        self.conn = np.array([[node.Id - 1 for node in g] for g in self.model_part.GetSubModelPart("Fluid").Geometries])
        x = self.X[self.conn]
        jacobian = np.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]], axis=2)
        reference_gradients = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
        self.gradients = np.einsum("ni,eid->end", reference_gradients, np.linalg.inv(jacobian))
        self.areas = 0.5 * np.abs(np.linalg.det(jacobian))
        self.weight = np.zeros(len(self.X)) # 1 in the nodes of the cylinder, 0 in the rest
        self.weight[[node.Id - 1 for node in self.model_part.GetSubModelPart("Cylinder").Nodes]] = 1.0
        self.probe = int(np.argmin(np.linalg.norm(self.X - [1.75, 0.5], axis=1)))
        self.v_old = self._GetVelocity()
        self.output_file = open("cylinder.dat", "w")
        self.output_file.write("# time drag lift probe_v scalar_min scalar_max max|c1+c2-1|\n")

    def _GetVelocity(self):
        return np.array([[node.GetSolutionStepValue(KM.VELOCITY_X), node.GetSolutionStepValue(KM.VELOCITY_Y)] for node in self.model_part.Nodes])

    def _ComputeForce(self, v):
        """Force on the cylinder from the weak form, -int(w·rho·Du/Dt + grad(w)·sigma), which is more accurate than the wall traction."""
        p = np.array([node.GetSolutionStepValue(KM.PRESSURE) for node in self.model_part.Nodes])
        v_el, w_el = v[self.conn], self.weight[self.conn]
        grad_v = np.einsum("end,enk->ekd", self.gradients, v_el)
        grad_w = np.einsum("end,en->ed", self.gradients, w_el)
        sigma = self.dyn_visc * (grad_v + grad_v.swapaxes(1, 2)) - p[self.conn].mean(axis=1)[:, None, None] * np.eye(2)
        mass = (np.ones((3, 3)) + np.eye(3)) / 12.0
        material_derivative = (v_el - self.v_old[self.conn]) / self.dt + np.einsum("ekd,end->enk", grad_v, v_el)
        inertia = self.rho * np.einsum("en,nm,emk->ek", w_el, mass, material_derivative)
        return -(self.areas[:, None] * (inertia + np.einsum("ed,ekd->ek", grad_w, sigma))).sum(axis=0)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        v = self._GetVelocity()
        force = self._ComputeForce(v)
        c = np.array([[node.GetSolutionStepValue(KM.MIXTURE_FRACTION), node.GetSolutionStepValue(KM.AUX_DISTANCE)] for node in self.model_part.Nodes])
        self.output_file.write(f"{self.time:.6g} {force[0]:.8g} {force[1]:.8g} {v[self.probe, 1]:.8g} {c.min():.4e} {c.max():.8g} {abs(c.sum(axis=1) - 1.0).max():.4e}\n")
        self.output_file.flush()
        self.v_old = v

    def Finalize(self):
        super().Finalize()
        self.output_file.close()
        fields = {variable.Name(): [node.GetSolutionStepValue(variable) for node in self.model_part.Nodes] for variable in (KM.PRESSURE, KM.MIXTURE_FRACTION, KM.AUX_DISTANCE)}
        np.savez("final_fields.npz", X=self.X, connectivity=self.conn, VELOCITY=self._GetVelocity(), **fields)


if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    CylinderAnalysis(KM.Model(), parameters).Run()
