import csv
import json
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
A block slides on a base following a circle, with the parameters of the law of Coulomb (isotropic) or the orthotropic
one of cases.json. Writes the increments of slip and the forces in <case>.csv

Usage: python3 MainKratos.py [case] [case] ... (all of them by default)
"""

class AnisotropicSlidingAnalysis(StructuralMechanicsAnalysis):

    def __init__(self, model, parameters, name):
        super().__init__(model, parameters)
        self.name = name
        self.rows = []
        self.not_converged = 0

    def SolveSolutionStep(self):
        is_converged = super().SolveSolutionStep()
        self.not_converged += not is_converged
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        block_nodes = self.model["Structure.SlaveSurface"].Nodes
        base_nodes = self.model["Structure.BaseBottom"].Nodes
        slip = [sum(node.GetSolutionStepValue(variable) - node.GetSolutionStepValue(variable, 1) for node in block_nodes)/len(block_nodes) for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y)]
        reaction = [sum(node.GetSolutionStepValue(variable) for node in base_nodes) for variable in (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)]
        # The friction force on the base, with the direction of the slip of the block
        self.rows.append([self.time, slip[0], slip[1], -reaction[0], -reaction[1], reaction[2]])

    def Finalize(self):
        super().Finalize()
        with open(self.name + ".csv", "w", newline="") as results_file:
            writer = csv.writer(results_file)
            writer.writerow(["time", "slip_x", "slip_y", "friction_x", "friction_y", "normal_force"])
            writer.writerows(self.rows)
        print("{}: {} steps, {} without convergence".format(self.name, len(self.rows), self.not_converged))


if __name__ == "__main__":

    with open("cases.json", 'r') as cases_file:
        cases = json.load(cases_file)

    for name in sys.argv[1:] or cases:
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = json.load(parameter_file)
        contact_settings = parameters["processes"]["contact_process_list"][0]["Parameters"]
        contact_settings["frictional_law"] = "Coulomb" if name == "isotropic" else "OrthotropicCoulomb"
        contact_settings["frictional_law_parameters"] = {"0" : cases[name]}

        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        AnisotropicSlidingAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), name).Run()
