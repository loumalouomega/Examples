import csv

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Fretting of a cylindrical pad on a flat specimen, with a friction coefficient which grows with the frictional work.
Writes the evolution of the forces in evolution.csv, and the profiles of the contact in profiles.csv

Usage: python3 MainKratos.py
"""

class FrettingWearAnalysis(StructuralMechanicsAnalysis):

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.evolution = []
        self.profiles = []
        self.not_converged = 0

    def SolveSolutionStep(self):
        is_converged = super().SolveSolutionStep()
        self.not_converged += not is_converged
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        structure = self.model["Structure"]
        top_nodes = structure.GetSubModelPart("PadTop").Nodes
        displacement = next(iter(top_nodes)).GetSolutionStepValue(KM.DISPLACEMENT_X)
        reaction = [sum(node.GetSolutionStepValue(variable) for node in top_nodes) for variable in (KM.REACTION_X, KM.REACTION_Y)]
        self.evolution.append([self.time, displacement, reaction[0], -reaction[1]])

        # The profiles at the end of the loading, and at the end of each cycle
        if self.time > 0.99 and abs(self.time - round(self.time)) < 1.0e-6:
            scale_factor = structure.ProcessInfo[KM.SCALE_FACTOR]
            for node in sorted(structure.GetSubModelPart("PadSurface").Nodes, key=lambda node: node.X0):
                pressure = scale_factor * node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER_Y)
                self.profiles.append([round(self.time) - 1, node.X0, pressure, node.GetValue(CSMA.FRICTIONAL_WORK), node.GetValue(CSMA.WEAR_DEPTH)])

    def Finalize(self):
        super().Finalize()
        for name, header, rows in (
            ("evolution", ["time", "displacement", "tangential_force", "normal_force"], self.evolution),
            ("profiles", ["cycle", "x", "pressure", "frictional_work", "wear_depth"], self.profiles)):
            with open(name + ".csv", "w", newline="") as results_file:
                writer = csv.writer(results_file)
                writer.writerow(header)
                writer.writerows(rows)
        print("{} steps, {} without convergence".format(len(self.evolution), self.not_converged))


if __name__ == "__main__":

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())

    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    FrettingWearAnalysis(KM.Model(), parameters).Run()
