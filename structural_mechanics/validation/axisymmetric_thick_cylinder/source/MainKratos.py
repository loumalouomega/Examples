"""Thick-walled cylinder with internal pressure in large strains

Usage: python3 MainKratos.py
It compares the axisymmetric elements with the equivalent 3D ones, and with a semi-analytical solution in the case of
the total Lagrangian elements. The results are written in the folder "results"
"""
import os
import sys
import numpy as np

import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from create_mesh import INNER_RADIUS, OUTER_RADIUS, RADIAL_DIVISIONS
from reference_solution import ThickCylinder

PRESSURE = 1.0e5
YOUNG_MODULUS = 1.0e6
POISSON_RATIO = 0.3


class ThickCylinderAnalysis(StructuralMechanicsAnalysis):
    """Stores the displacement of the inner surface in each step"""

    def __init__(self, model, parameters, updated_lagrangian):
        super().__init__(model, parameters)
        self.updated_lagrangian = updated_lagrangian
        self.history = [[0.0, 0.0]]

    def ModifyInitialGeometry(self):
        """The meshes have total Lagrangian elements"""
        if self.updated_lagrangian:
            is_axisymmetric = self.model["Structure"].ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] == 2
            settings = KratosMultiphysics.Parameters("""{"element_name" : "", "condition_name" : ""}""")
            settings["element_name"].SetString("AxisymUpdatedLagrangianElement2D9N" if is_axisymmetric else "UpdatedLagrangianElement3D27N")
            settings["condition_name"].SetString("AxisymLineLoadCondition2D3N" if is_axisymmetric else "SurfaceLoadCondition3D9N")
            KratosMultiphysics.ReplaceElementsAndConditionsProcess(self.model["Structure"], settings).Execute()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        # The first node is in the X axis, so the displacement in X is the radial one in all the cases
        displacement = self.model["Structure"].GetNode(1).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_X)
        self.history.append([PRESSURE * self.time, displacement])

    def RadialProfile(self):
        """Initial radius, displacement, radial and hoop stresses in the Gauss points (mean value in the circumference)

        The stress is the one computed by the constitutive law, this is the second Piola-Kirchhoff stress in the total
        Lagrangian elements and the Cauchy stress in the updated Lagrangian ones
        """
        model_part = self.model["Structure"]
        is_axisymmetric = model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] == 2
        stress_variable = KratosMultiphysics.CAUCHY_STRESS_VECTOR if self.updated_lagrangian else KratosMultiphysics.PK2_STRESS_VECTOR
        current, stresses = [], []
        for element in model_part.Elements:
            current += element.GetIntegrationPoints()
            stresses += element.CalculateOnIntegrationPoints(stress_variable, model_part.ProcessInfo)
        # The initial position, the simulation is already finished so the mesh can be moved back
        KratosMultiphysics.VariableUtils().UpdateCurrentToInitialConfiguration(model_part.Nodes)
        initial = [point for element in model_part.Elements for point in element.GetIntegrationPoints()]

        # The points are grouped by its position in the thickness (3 integration points per element)
        elements = np.linspace(INNER_RADIUS, OUTER_RADIUS, RADIAL_DIVISIONS + 1)
        gauss_radius = np.sort([0.5 * (a + b) + 0.5 * (b - a) * xi for a, b in zip(elements[:-1], elements[1:]) for xi in (-np.sqrt(0.6), 0.0, np.sqrt(0.6))])
        profile = {}
        for point, initial_point, stress in zip(current, initial, stresses):
            if is_axisymmetric: # The order is radial, axial and hoop
                values = (initial_point[0], point[0], stress[0], stress[2])
            else: # Rotation to cylindrical coordinates
                r = np.hypot(point[0], point[1])
                c, s = point[0] / r, point[1] / r
                values = (np.hypot(initial_point[0], initial_point[1]), r, c**2 * stress[0] + s**2 * stress[1] + 2.0 * s * c * stress[3], s**2 * stress[0] + c**2 * stress[1] - 2.0 * s * c * stress[3])
            profile.setdefault(int(np.argmin(np.abs(gauss_radius - values[0]))), []).append(values)
        profile = np.array([np.mean(values, axis=0) for _, values in sorted(profile.items())])
        profile[:, 1] -= profile[:, 0]
        return profile


def RunCase(name, element):
    with open(name + "_parameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    if "--vtk" not in sys.argv:
        parameters.RemoveValue("output_processes")

    simulation = ThickCylinderAnalysis(KratosMultiphysics.Model(), parameters, element == "UpdatedLagrangian")
    simulation.Run()
    return simulation


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    summary = []
    history, profile = {}, {}
    for element in ("TotalLagrangian", "UpdatedLagrangian"):
        for name in ("axisymmetric", "solid"):
            simulation = RunCase(name, element)
            history[name, element] = np.array(simulation.history)
            profile[name, element] = simulation.RadialProfile()
            np.savetxt(f"results/{name}_{element}_history.csv", history[name, element], delimiter=",", header="pressure,inner_displacement", comments="")
            np.savetxt(f"results/{name}_{element}_profile.csv", profile[name, element], delimiter=",", header="initial_radius,displacement,radial_stress,hoop_stress", comments="")

        difference = history["axisymmetric", element][-1, 1] / history["solid", element][-1, 1] - 1.0
        stress_difference = np.max(np.abs(profile["axisymmetric", element][:, 2:] - profile["solid", element][:, 2:])) / PRESSURE
        summary.append(f"{element}: displacement of the inner surface {history['axisymmetric', element][-1, 1]:.6f}. Difference with the 3D elements {difference:.3%}, maximum difference in the stresses / pressure {stress_difference:.3%}")

    reference = [[0.0, 0.0]] + [[p, ThickCylinder(p, INNER_RADIUS, OUTER_RADIUS, YOUNG_MODULUS, POISSON_RATIO)[1][0]] for p in np.linspace(0.1, 1.0, 10) * PRESSURE]
    np.savetxt("results/reference_history.csv", reference, delimiter=",", header="pressure,inner_displacement", comments="")
    reference_profile = np.array(ThickCylinder(PRESSURE, INNER_RADIUS, OUTER_RADIUS, YOUNG_MODULUS, POISSON_RATIO))
    np.savetxt("results/reference_profile.csv", reference_profile.T, delimiter=",", header="initial_radius,displacement,radial_stress,hoop_stress", comments="")

    difference = history["axisymmetric", "TotalLagrangian"][-1, 1] / reference[-1][1] - 1.0
    solution = profile["axisymmetric", "TotalLagrangian"]
    stress_difference = max(np.max(np.abs(solution[:, i] - np.interp(solution[:, 0], reference_profile[0], reference_profile[i]))) for i in (2, 3)) / PRESSURE
    summary.append(f"Semi-analytical solution: displacement of the inner surface {reference[-1][1]:.6f}. Difference of the axisymmetric total Lagrangian {difference:.3%}, maximum difference in the stresses / pressure {stress_difference:.3%}")
    print("\n" + "\n".join(summary))
