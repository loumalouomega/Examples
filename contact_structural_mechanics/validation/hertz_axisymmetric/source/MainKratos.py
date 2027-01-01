"""Runs the axisymmetric Hertz benchmarks and compares them with the analytical solution

Usage: python3 MainKratos.py
The results are written in the folder "results", and plot_results.py creates the figures from them
"""
import os
import sys
import numpy as np

import KratosMultiphysics
import KratosMultiphysics.ContactStructuralMechanicsApplication as ContactStructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

RADIUS = 6.1237
POISSON_RATIO = 0.29
AXIS_STEP = 2 # The step where the stresses in the axis are compared (the contact area is small with respect to the sphere)

# name : (pressure applied in the base at the end, relative radius of curvature, equivalent modulus)
CASES = {
    "hertz_sphere_plane" : (5.0e5, RADIUS, 1.0e8 / (1.0 - POISSON_RATIO**2)),
    "hertz_two_spheres"  : (1.0e3, RADIUS / 2.0, 1.0 / ((1.0 - POISSON_RATIO**2) * (1.0 / 1.0e8 + 1.0 / 1.0e6)))
}

# mortar_type : contact_type
FORMULATIONS = {
    "ALMContactFrictionless"           : "Frictionless",
    "ALMContactFrictionlessComponents" : "FrictionlessComponents"
}


def HertzSolution(force, relative_radius, equivalent_modulus):
    """Contact radius and maximum contact pressure"""
    contact_radius = (3.0 * force * relative_radius / (4.0 * equivalent_modulus))**(1.0 / 3.0)
    return contact_radius, 3.0 * force / (2.0 * np.pi * contact_radius**2)


class HertzAnalysis(StructuralMechanicsAnalysis):
    """Stores the contact radius and the pressure profile at the end of each step"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.history = []
        self.axis_stresses = None

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        slave_nodes = [node for node in self.model["Structure.Contact_Part"].Nodes if node.Is(KratosMultiphysics.SLAVE)]
        slave_nodes.sort(key=lambda node: node.X)
        radius = np.array([node.X for node in slave_nodes])
        active = sum(1 for node in slave_nodes if node.Is(KratosMultiphysics.ACTIVE))
        pressure = np.array([-node.GetValue(ContactStructuralMechanicsApplication.AUGMENTED_NORMAL_CONTACT_PRESSURE) for node in slave_nodes])
        # The limit of the contact is between the last active node and the first inactive one
        contact_radius = 0.5 * (radius[active - 1] + radius[active])
        self.history.append((self.time, contact_radius, radius[:active], pressure[:active]))
        if len(self.history) == AXIS_STEP:
            self.axis_stresses = self.AxisStresses(self.model["Structure.Parts_" + ("sphere" if self.model.HasModelPart("Structure.Parts_sphere") else "upper")])

    def AxisStresses(self, model_part):
        """Position, axial, radial and hoop stress in the Gauss points next to the axis of revolution"""
        process_info = self.model["Structure"].ProcessInfo
        axis = {node.Id for node in self.model["Structure.Symmetry_axis"].Nodes}
        results = []
        for element in model_part.Elements:
            if sum(node.Id in axis for node in element.GetNodes()) == 2:
                points = element.GetIntegrationPoints()
                stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, process_info)
                minimum_radius = min(point[0] for point in points)
                results += [[point[1], stress[1], stress[0], stress[2]] for point, stress in zip(points, stresses) if point[0] < 1.5 * minimum_radius]
        return np.array(sorted(results))


def RunCase(name, mortar_type):
    with open(name + "_parameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    parameters["solver_settings"]["contact_settings"]["mortar_type"].SetString(mortar_type)
    parameters["processes"]["contact_process_list"][0]["Parameters"]["contact_type"].SetString(FORMULATIONS[mortar_type])
    if "--vtk" not in sys.argv:
        parameters.RemoveValue("output_processes")

    simulation = HertzAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()
    return simulation


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    summary = []
    for name, (load, relative_radius, equivalent_modulus) in CASES.items():
        for mortar_type in FORMULATIONS:
            simulation = RunCase(name, mortar_type)
            evolution = []
            for time, contact_radius, _, pressure in simulation.history:
                force = load * time**3 * np.pi * RADIUS**2
                evolution.append([force, contact_radius, pressure[0], *HertzSolution(force, relative_radius, equivalent_modulus)])
            np.savetxt(f"results/{name}_{mortar_type}_evolution.csv", evolution, delimiter=",", header="force,contact_radius,maximum_pressure,hertz_contact_radius,hertz_maximum_pressure", comments="")
            np.savetxt(f"results/{name}_{mortar_type}_pressure.csv", np.column_stack(simulation.history[-1][2:]), delimiter=",", header="radius,pressure", comments="")
            if name == "hertz_sphere_plane":
                np.savetxt(f"results/{name}_{mortar_type}_axis.csv", simulation.axis_stresses, delimiter=",", header="height,axial_stress,radial_stress,hoop_stress", comments="")
            summary += [(name, mortar_type, *evolution[i]) for i in (0, 4, -1)]

    print(f"\n{'case':20s}{'formulation':34s}{'force':>11s}{'a/R':>7s}{'a':>9s}{'a Hertz':>9s}{'p0':>12s}{'p0 Hertz':>12s}{'error p0':>10s}")
    for name, mortar_type, force, a, p0, a_hertz, p0_hertz in summary:
        print(f"{name:20s}{mortar_type:34s}{force:11.4e}{a_hertz / RADIUS:7.3f}{a:9.4f}{a_hertz:9.4f}{p0:12.4e}{p0_hertz:12.4e}{p0 / p0_hertz - 1.0:10.2%}")
