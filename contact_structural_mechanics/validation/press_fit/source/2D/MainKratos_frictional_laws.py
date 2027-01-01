import csv
import json
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Runs the 2D press fit with the frictional laws of frictional_laws.json, and writes the evolution of the
horizontal reaction of each one in reaction_<law>.csv, and the contact tractions of some steps in
tractions_<law>.csv

Usage: python3 MainKratos_frictional_laws.py [law] [law] ... (all of them by default)
"""

class PressFitAnalysis(StructuralMechanicsAnalysis):

    def __init__(self, model, parameters, name):
        super().__init__(model, parameters)
        self.name = name
        self.reactions = []
        self.tractions = []
        self.not_converged = 0

    def SolveSolutionStep(self):
        is_converged = super().SolveSolutionStep()
        self.not_converged += not is_converged
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        structure = self.model["Structure"]
        nodes = structure.GetSubModelPart("DISPLACEMENT_Displacement_Auto3").Nodes
        self.reactions.append([self.time, sum(node.GetSolutionStepValue(KM.REACTION_X) for node in nodes)])

        scale_factor = structure.ProcessInfo[KM.SCALE_FACTOR]
        for node in structure.GetSubModelPart("CONTACT_Contact_slave_Auto1").Nodes:
            if node.Is(KM.ACTIVE):
                multiplier = scale_factor * node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER)
                normal = node.GetSolutionStepValue(KM.NORMAL)
                pressure = -(multiplier[0] * normal[0] + multiplier[1] * normal[1])
                self.tractions.append([self.time, node.Id, pressure, (multiplier[0] * normal[1] - multiplier[1] * normal[0]), int(node.Is(KM.SLIP))])

    def Finalize(self):
        super().Finalize()
        for name, header, rows in (("reaction", ["time", "reaction"], self.reactions), ("tractions", ["time", "node", "pressure", "tangential_traction", "slip"], self.tractions)):
            with open("{}_{}.csv".format(name, self.name), "w", newline="") as results_file:
                writer = csv.writer(results_file)
                writer.writerow(header)
                writer.writerows(rows)
        print("{}: {} steps, {} without convergence".format(self.name, len(self.reactions), self.not_converged))


if __name__ == "__main__":

    with open("frictional_laws.json", 'r') as laws_file:
        laws = json.load(laws_file)

    for name in sys.argv[1:] or laws:
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = json.load(parameter_file)
        parameters["solver_settings"]["echo_level"] = 0
        parameters["output_processes"] = {}
        contact_settings = parameters["processes"]["contact_process_list"][0]["Parameters"]
        contact_settings.pop("friction_coefficients")
        contact_settings["tangent_factor"] = 1.0 # With 2.5e-2, the default value of previous versions, more steps do not converge
        contact_settings["frictional_law"] = laws[name]["frictional_law"]
        contact_settings["frictional_law_parameters"] = {"0" : laws[name]["parameters"]}

        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        PressFitAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), name).Run()
