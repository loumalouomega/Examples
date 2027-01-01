import csv
import json
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
import KratosMultiphysics.ConvectionDiffusionApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Stops a rail which moves under a brake pad, with the thermo-mechanical contact solver. The velocity of the rail is not
imposed, it comes from the friction force. Writes the evolution in evolution_<law>.csv, and the temperatures of one
step in temperature_<law>.csv

Usage: python3 MainKratos.py [law] [law] (Coulomb and ThermalCoulomb by default)
"""

MASS = 3000.0 # By unit of thickness
INITIAL_VELOCITY = 10.0
INITIAL_TEMPERATURE = 20.0
SNAPSHOT_TIME = 0.04

LAWS = {
    "Coulomb"        : {"FRICTION_COEFFICIENT" : 0.4},
    "ThermalCoulomb" : {"FRICTION_COEFFICIENT" : 0.4, "FRICTION_REFERENCE_TEMPERATURE" : 20.0, "FRICTION_LIMIT_TEMPERATURE" : 600.0, "FRICTION_TEMPERATURE_EXPONENT" : 1.0}
}

class ThermalBrakeAnalysis(StructuralMechanicsAnalysis):

    def __init__(self, model, parameters, name):
        super().__init__(model, parameters)
        self.name = name
        self.velocity = INITIAL_VELOCITY
        self.distance = 0.0
        self.friction_force = 0.0
        self.heat = 0.0
        self.not_converged = 0
        self.rows = []
        self.snapshot = []

    def Initialize(self):
        super().Initialize()
        self.structure = self.model["Structure"]
        KM.VariableUtils().SetVariable(KM.TEMPERATURE, INITIAL_TEMPERATURE, self.structure.Nodes)
        for variable in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y):
            KM.VariableUtils().ApplyFixity(variable, True, self.structure.GetSubModelPart("RailBase").Nodes)

    def KeepAdvancingSolutionLoop(self):
        return self.velocity > 0.0 and super().KeepAdvancingSolutionLoop()

    def ApplyBoundaryConditions(self):
        delta_time = self.structure.ProcessInfo[KM.DELTA_TIME]
        self.velocity = max(self.velocity - self.friction_force/MASS * delta_time, 0.0)
        self.distance += self.velocity * delta_time
        # The whole rail is moved, not only the base, and before the contact search (which is done by the process of the
        # contact). The increments are not small compared with the elements, and the search needs the new position
        for node in self.structure.GetSubModelPart("Rail").Nodes:
            displacement = node.GetSolutionStepValue(KM.DISPLACEMENT_X, 1) + self.velocity * delta_time
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, displacement)
            node.X = node.X0 + displacement
        super().ApplyBoundaryConditions()

    def SolveSolutionStep(self):
        is_converged = super().SolveSolutionStep()
        self.not_converged += not is_converged
        return is_converged

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        base_nodes = self.structure.GetSubModelPart("RailBase").Nodes
        self.friction_force = abs(sum(node.GetSolutionStepValue(KM.REACTION_X) for node in base_nodes))
        normal_force = sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in base_nodes)
        self.heat += self._GetSolver().frictional_power * self.structure.ProcessInfo[KM.DELTA_TIME]
        pad, rail = ([node.GetSolutionStepValue(KM.TEMPERATURE) for node in self.structure.GetSubModelPart(name).Nodes] for name in ("PadSurface", "RailSurface"))
        self.rows.append([self.time, self.velocity, self.distance, normal_force, self.friction_force, self.heat, sum(pad)/len(pad), max(pad), max(rail)])
        if self.time >= SNAPSHOT_TIME and not self.snapshot:
            self.snapshot = [[node.Id, node.X, node.Y, node.GetSolutionStepValue(KM.TEMPERATURE)] for node in self.structure.Nodes]

    def Finalize(self):
        super().Finalize()
        columns = ["time", "velocity", "distance", "normal_force", "friction_force", "heat", "pad_mean_temperature", "pad_max_temperature", "rail_max_temperature"]
        for name, header, rows in (("evolution", columns, self.rows), ("temperature", ["node", "x", "y", "temperature"], self.snapshot)):
            with open("{}_{}.csv".format(name, self.name), "w", newline="") as results_file:
                writer = csv.writer(results_file)
                writer.writerow(header)
                writer.writerows(rows)
        kinetic_energy = 0.5 * MASS * INITIAL_VELOCITY**2
        print("{}: {} steps, {} without convergence. Stopped in {:.4f} s and {:.4f} m. Heat/kinetic energy {:.4f}".format(
            self.name, len(self.rows), self.not_converged, self.time, self.distance, self.heat/kinetic_energy))


if __name__ == "__main__":

    for name in sys.argv[1:] or LAWS:
        with open("ProjectParameters.json", 'r') as parameter_file:
            parameters = json.load(parameter_file)
        contact_settings = parameters["processes"]["contact_process_list"][0]["Parameters"]
        contact_settings["frictional_law"] = name
        contact_settings["frictional_law_parameters"] = {"0" : LAWS[name]}

        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        ThermalBrakeAnalysis(KM.Model(), KM.Parameters(json.dumps(parameters)), name).Run()
