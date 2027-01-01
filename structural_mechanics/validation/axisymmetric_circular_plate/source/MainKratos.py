"""Clamped circular plate with a uniform pressure: small and large deflections

Usage: python3 MainKratos.py
The three axisymmetric formulations are compared with the plate theory. The results are written in the folder "results"
"""
import os
import sys
import numpy as np

import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from create_mesh import RADIUS, THICKNESS
from reference_solution import KirchhoffPlate, VonKarmanPlate

PRESSURE = 1.0e6
YOUNG_MODULUS = 2.1e11
POISSON_RATIO = 0.3


class CircularPlateAnalysis(StructuralMechanicsAnalysis):
    """Stores the deflection of the center in each step"""

    def __init__(self, model, parameters, element):
        super().__init__(model, parameters)
        self.element = element
        self.history = []

    def ModifyInitialGeometry(self):
        """The mesh has total Lagrangian elements"""
        if self.element != "TotalLagrangian":
            settings = KratosMultiphysics.Parameters("""{"condition_name" : "AxisymLineLoadCondition2D3N"}""")
            settings.AddString("element_name", "Axisym" + self.element + "Element2D8N")
            KratosMultiphysics.ReplaceElementsAndConditionsProcess(self.model["Structure"], settings).Execute()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        center = next(iter(self.model["Structure.Center"].Nodes))
        self.history.append([PRESSURE * self.time, -center.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y)])


def RunCase(element):
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    if element == "SmallDisplacement": # The mesh is not moved, so the pressure is always applied in the initial configuration
        parameters["solver_settings"].AddBool("move_mesh_flag", False)
    if "--vtk" not in sys.argv:
        parameters.RemoveValue("output_processes")

    simulation = CircularPlateAnalysis(KratosMultiphysics.Model(), parameters, element)
    simulation.Run()
    return np.array(simulation.history)


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    summary = []
    for element in ("SmallDisplacement", "TotalLagrangian", "UpdatedLagrangian"):
        history = RunCase(element)
        theory = KirchhoffPlate if element == "SmallDisplacement" else VonKarmanPlate
        reference = np.array([theory(pressure, RADIUS, THICKNESS, YOUNG_MODULUS, POISSON_RATIO) for pressure in history[:, 0]])
        np.savetxt(f"results/{element}.csv", np.column_stack((history, reference)), delimiter=",", header="pressure,deflection,reference", comments="")
        for i in (0, 4, 9):
            summary.append(f"{element:18s} pressure {history[i, 0]:.2e}  deflection / thickness {history[i, 1] / THICKNESS:.4f}  theory {reference[i] / THICKNESS:.4f}  difference {history[i, 1] / reference[i] - 1.0:.2%}")
    print("\n" + "\n".join(summary))
