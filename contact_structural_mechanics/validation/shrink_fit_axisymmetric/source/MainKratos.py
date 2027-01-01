"""Shrink fit of a shaft in a hub, and push-out of the shaft

Usage: python3 MainKratos.py
The results are written in the folder "results", and plot_results.py creates the figures from them
"""
import os
import sys
import numpy as np

import KratosMultiphysics
import KratosMultiphysics.ContactStructuralMechanicsApplication as ContactStructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from create_mesh import INNER_RADIUS, OUTER_RADIUS, LENGTH, INTERFERENCE

SHAFT = (2.1e11, 0.30) # Young modulus and Poisson ratio
HUB = (7.0e10, 0.33)
FRICTION_COEFFICIENTS = (0.05, 0.10, 0.15)


def LamePressure():
    """Contact pressure of a shrink fit with free ends (plane stress)"""
    a, b = INNER_RADIUS, OUTER_RADIUS
    compliance = ((b**2 + a**2) / (b**2 - a**2) + HUB[1]) / HUB[0] + (1.0 - SHAFT[1]) / SHAFT[0]
    return INTERFERENCE / (a * compliance)


class ShrinkFitAnalysis(StructuralMechanicsAnalysis):
    """Stores the push-out curve: displacement of the shaft, reaction of the shaft and normal contact force"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.history = []

    def ContactPressure(self):
        slave_nodes = [node for node in self.model["Structure.Contact_Part"].Nodes if node.Is(KratosMultiphysics.SLAVE)]
        slave_nodes.sort(key=lambda node: node.Y)
        return np.array([[node.Y, node.X, -node.GetValue(ContactStructuralMechanicsApplication.AUGMENTED_NORMAL_CONTACT_PRESSURE)] for node in slave_nodes])

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        base_nodes = self.model["Structure.Shaft_base"].Nodes
        displacement = next(iter(base_nodes)).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y)
        reaction = sum(node.GetSolutionStepValue(KratosMultiphysics.REACTION_Y) for node in base_nodes)
        height, radius, pressure = self.ContactPressure().T
        traction = 2.0 * np.pi * radius * pressure
        normal_force = np.sum(0.5 * (traction[1:] + traction[:-1]) * np.diff(height))
        self.history.append([displacement, abs(reaction), normal_force])

    def RadialProfile(self):
        """Radius, radial stress and hoop stress in the elements at the middle height"""
        process_info = self.model["Structure"].ProcessInfo
        profile = []
        for element in self.model["Structure"].Elements:
            heights = [node.Y0 for node in element.GetNodes()]
            if min(heights) <= 0.5001 * LENGTH and max(heights) > 0.5001 * LENGTH:
                points = element.GetIntegrationPoints()
                stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, process_info)
                # The mean value of the element
                profile.append([np.mean([point[0] for point in points]), *np.mean([[stress[0], stress[2]] for stress in stresses], axis=0)])
        return np.array(sorted(profile))


def RunCase(contact_type, friction_coefficient = 0.0):
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    contact_parameters = parameters["processes"]["contact_process_list"][0]["Parameters"]
    if contact_type == "Frictional":
        contact_parameters["friction_coefficients"]["0"].SetDouble(friction_coefficient)
    else: # Only the shrink fit
        parameters["solver_settings"]["contact_settings"]["mortar_type"].SetString("ALMContact" + contact_type)
        contact_parameters["contact_type"].SetString(contact_type)
        contact_parameters.RemoveValue("friction_coefficients")
        parameters["problem_data"]["end_time"].SetDouble(0.9999)
    if "--vtk" not in sys.argv:
        parameters.RemoveValue("output_processes")

    simulation = ShrinkFitAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()
    return simulation


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    lame_pressure = LamePressure()
    lame_normal_force = lame_pressure * 2.0 * np.pi * INNER_RADIUS * LENGTH
    summary = [f"Analytical contact pressure: {lame_pressure:.4e}"]

    for contact_type in ("Frictionless", "FrictionlessComponents"):
        simulation = RunCase(contact_type)
        pressure = simulation.ContactPressure()
        np.savetxt(f"results/{contact_type}_pressure.csv", pressure, delimiter=",", header="height,radius,pressure", comments="")
        np.savetxt(f"results/{contact_type}_profile.csv", simulation.RadialProfile(), delimiter=",", header="radius,radial_stress,hoop_stress", comments="")
        ratio = pressure[:, 2] / lame_pressure
        summary.append(f"{contact_type}: contact pressure / analytical. Mean {np.mean(ratio):.4f}, minimum {np.min(ratio):.4f}, maximum {np.max(ratio):.4f}")

    for friction_coefficient in FRICTION_COEFFICIENTS:
        history = np.array(RunCase("Frictional", friction_coefficient).history)
        np.savetxt(f"results/Frictional_{friction_coefficient:.2f}_push_out.csv", history, delimiter=",", header="displacement,reaction,normal_force", comments="")
        _, reaction, normal_force = history[-1]
        summary.append(f"Friction {friction_coefficient:.2f}: push-out force {reaction:.4e}, / (friction * normal force) {reaction / (friction_coefficient * normal_force):.4f}, / (friction * analytical normal force) {reaction / (friction_coefficient * lame_normal_force):.4f}")

    print("\n" + "\n".join(summary))
