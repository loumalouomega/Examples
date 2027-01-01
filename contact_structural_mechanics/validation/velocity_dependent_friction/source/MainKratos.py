import csv
import json
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
A block pressed against a base and pulled by springs, with the laws and loadings of cases.json. Writes the evolution
of each case in <case>.csv

Usage: python3 MainKratos.py [case] [case] ... (all of them by default)
"""

SPRING_LENGTH = 0.05 # The three springs have a section of 1.0

class SpringSliderAnalysis(StructuralMechanicsAnalysis):

    def __init__(self, model, parameters, name, spring_stiffness):
        super().__init__(model, parameters)
        self.name = name
        self.spring_stiffness = spring_stiffness
        self.rows = []
        self.not_converged = 0

    def Initialize(self):
        super().Initialize()
        springs = self.model["Structure.Springs"].Elements
        for spring in springs:
            spring.Properties[KM.YOUNG_MODULUS] = self.spring_stiffness * SPRING_LENGTH/len(springs)

    def SolveSolutionStep(self):
        is_converged = super().SolveSolutionStep()
        self.not_converged += not is_converged
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        block_nodes = self.model["Structure.SlaveSurface"].Nodes
        base_nodes = self.model["Structure.BaseBottom"].Nodes
        loading_nodes = self.model["Structure.LoadingPoint"].Nodes
        slip = sum(node.GetSolutionStepValue(KM.DISPLACEMENT_X) for node in block_nodes)/len(block_nodes)
        spring_force = sum(node.GetSolutionStepValue(KM.REACTION_X) for node in loading_nodes)
        friction_force = -sum(node.GetSolutionStepValue(KM.REACTION_X) for node in base_nodes)
        normal_force = sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in base_nodes)
        self.rows.append([self.time, slip, spring_force, friction_force, normal_force])

    def Finalize(self):
        super().Finalize()
        with open(self.name + ".csv", "w", newline="") as results_file:
            writer = csv.writer(results_file)
            writer.writerow(["time", "slip", "spring_force", "friction_force", "normal_force"])
            writer.writerows(self.rows)
        print("{}: {} steps, {} without convergence".format(self.name, len(self.rows), self.not_converged))


if __name__ == "__main__":

    with open("cases.json", 'r') as cases_file:
        cases = json.load(cases_file)

    for name in sys.argv[1:] or cases:
        case = cases[name]
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = json.load(parameter_file)
        parameters["problem_data"]["end_time"] = case["end_time"]
        parameters["solver_settings"]["solver_type"] = case["solver_type"]
        parameters["solver_settings"]["time_stepping"] = case["time_stepping"]
        contact_settings = parameters["processes"]["contact_process_list"][0]["Parameters"]
        contact_settings["frictional_law"] = case["frictional_law"]
        contact_settings["frictional_law_parameters"] = {"0" : case["parameters"]}
        for displacement, start, end in case["loading"]:
            parameters["processes"]["constraints_process_list"].append({
                "python_module" : "assign_vector_variable_process",
                "kratos_module" : "KratosMultiphysics",
                "Parameters"    : {
                    "model_part_name" : "Structure.LoadingPoint",
                    "variable_name"   : "DISPLACEMENT",
                    "value"           : [displacement, 0.0, 0.0],
                    "interval"        : [start, end]
                }
            })

        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        SpringSliderAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), name, case["spring_stiffness"]).Run()
