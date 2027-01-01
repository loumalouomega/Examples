import csv

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
A block slides over a strip of two materials with a lubricated zone. The friction is defined between materials, in Tribology.json
Writes the evolution of the forces in evolution.csv, and the friction coefficient of the nodes of the block in profiles.csv

Usage: python3 MainKratos.py
"""

class SlidingAnalysis(StructuralMechanicsAnalysis):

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
        top_nodes = structure.GetSubModelPart("BlockTop").Nodes
        displacement = next(iter(top_nodes)).GetSolutionStepValue(KM.DISPLACEMENT_X)
        reaction = [sum(node.GetSolutionStepValue(variable) for node in top_nodes) for variable in (KM.REACTION_X, KM.REACTION_Y)]
        self.evolution.append([self.time, displacement, reaction[0], -reaction[1]])
        for node in sorted(structure.GetSubModelPart("BlockSurface").Nodes, key=lambda node: node.X0):
            # The friction coefficient corresponds to the position at the beginning of the step
            self.profiles.append([self.time, node.X0 + node.GetSolutionStepValue(KM.DISPLACEMENT_X, 1), node.GetValue(KM.FRICTION_COEFFICIENT)])

    def Finalize(self):
        super().Finalize()
        for name, header, rows in (
            ("evolution", ["time", "displacement", "tangential_force", "normal_force"], self.evolution),
            ("profiles", ["time", "x", "friction_coefficient"], self.profiles)):
            with open(name + ".csv", "w", newline="") as results_file:
                writer = csv.writer(results_file)
                writer.writerow(header)
                writer.writerows(rows)
        print("{} steps, {} without convergence".format(len(self.evolution), self.not_converged))


if __name__ == "__main__":

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KM.Parameters(parameter_file.read())

    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    SlidingAnalysis(KM.Model(), parameters).Run()
