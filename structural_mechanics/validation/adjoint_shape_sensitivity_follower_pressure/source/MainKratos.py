"""Shape sensitivities of structures with a follower pressure and large displacements: adjoint against finite differences"""
import csv
import os
import random

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.StructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

PERTURBATION = 1.0e-3 # [mm] Of the finite differences
SHAPE_STEP = 0.02     # [mm] Largest movement of a node in the improvement of the shape
COMPONENTS = {"panel": 3, "dome": 2}


class PrimalAnalysis(StructuralMechanicsAnalysis):
    """Solves the structure after moving its nodes by shape_change = {node id : vector}"""

    def __init__(self, model, parameters, shape_change):
        super().__init__(model, parameters)
        self.shape_change = shape_change

    def ModifyInitialGeometry(self):
        for node_id, change in self.shape_change.items():
            node = self.model["Structure"].GetNode(node_id)
            node.X0, node.Y0, node.Z0 = (x + c for x, c in zip((node.X0, node.Y0, node.Z0), change))
            node.X, node.Y, node.Z = node.X0, node.Y0, node.Z0

    def GetDisplacements(self):
        return {node.Id: list(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)) for node in self.model["Structure"].Nodes}


class AdjointAnalysis(StructuralMechanicsAnalysis):
    """The adjoint problem is linear, and it is solved in the deformed configuration of the primal one"""

    def __init__(self, model, parameters, displacements):
        super().__init__(model, parameters)
        self.displacements = displacements

    def ModifyInitialGeometry(self):
        for node in self.model["Structure"].Nodes:
            displacement = self.displacements[node.Id]
            node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, displacement)
            node.X, node.Y, node.Z = (x + u for x, u in zip((node.X0, node.Y0, node.Z0), displacement))

    def GetSensitivities(self):
        return {node.Id: list(node.GetSolutionStepValue(KratosMultiphysics.SHAPE_SENSITIVITY)) for node in self.model["Structure"].Nodes}


def read_parameters(name, output=True):
    with open("ProjectParameters_{}.json".format(name)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    if not output:
        parameters["output_processes"] = KratosMultiphysics.Parameters("{}")
    return parameters


def solve_primal(name, shape_change, output=False):
    """Returns the deflection of the traced node (the response) and the displacements"""
    analysis = PrimalAnalysis(KratosMultiphysics.Model(), read_parameters(name + "_primal", output), shape_change)
    analysis.Run()
    displacements = analysis.GetDisplacements()
    traced_node = next(iter(analysis.model["Structure.traced_node"].Nodes))
    return displacements[traced_node.Id][COMPONENTS[name] - 1], displacements, analysis.model


def dot(sensitivities, shape_change):
    return sum(s * c for node_id, change in shape_change.items() for s, c in zip(sensitivities[node_id], change))


def run(name):
    response, displacements, primal_model = solve_primal(name, {}, True)
    adjoint = AdjointAnalysis(KratosMultiphysics.Model(), read_parameters(name + "_adjoint"), displacements)
    adjoint.Run()
    sensitivities = adjoint.GetSensitivities()
    print("\n{}: deflection of {:.4f} mm".format(name, response))

    # The nodes of the axis of the dome cannot leave it
    dimension = COMPONENTS[name]
    can_move = {node.Id: [d < dimension and not (name == "dome" and d == 0 and abs(node.X0) < 1.0e-9) for d in range(3)]
                for node in primal_model["Structure"].Nodes}

    # Each random movement of all the nodes checks all the sensitivities at once
    generator = random.Random(1)
    errors = []
    print("{:>18} {:>16} {:>20} {:>12}".format("random movement", "adjoint", "finite difference", "error"))
    for i in range(3):
        direction = {node_id: [generator.uniform(-1.0, 1.0) if move else 0.0 for move in moves] for node_id, moves in can_move.items()}
        plus, minus = (solve_primal(name, {node_id: [sign * PERTURBATION * d for d in change] for node_id, change in direction.items()})[0]
                       for sign in (1.0, -1.0))
        finite_difference = (plus - minus) / (2.0 * PERTURBATION)
        derivative = dot(sensitivities, direction)
        errors.append(abs(derivative / finite_difference - 1.0))
        print("{:>18} {:>16.8f} {:>20.8f} {:>12.1e}".format(i + 1, derivative, finite_difference, errors[-1]))

    # One step to reduce the deflection, without moving the clamped nodes
    clamped = {node.Id for node in primal_model["Structure.clamped"].Nodes}
    gradient = {node_id: [s if move else 0.0 for s, move in zip(sensitivities[node_id], moves)]
                for node_id, moves in can_move.items() if node_id not in clamped}
    largest = max(sum(s * s for s in g)**0.5 for g in gradient.values())
    sign = -1.0 if response > 0.0 else 1.0
    step = {node_id: [sign * SHAPE_STEP / largest * s for s in g] for node_id, g in gradient.items()}
    new_response = solve_primal(name, step)[0]
    print("Shape step of {} mm: change of deflection {:.4f} mm, predicted by the adjoint {:.4f} mm".format(
        SHAPE_STEP, new_response - response, dot(sensitivities, step)))

    with open("sensitivities_{}.csv".format(name), "w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["node", "x", "y", "z", "displacement_x", "displacement_y", "displacement_z", "sensitivity_x", "sensitivity_y", "sensitivity_z"])
        for node in primal_model["Structure"].Nodes:
            writer.writerow([node.Id, node.X0, node.Y0, node.Z0, *displacements[node.Id], *sensitivities[node.Id]])
    return errors, new_response - response, dot(sensitivities, step)


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    os.chdir(os.path.dirname(os.path.abspath(__file__)))

    results = {name: run(name) for name in COMPONENTS}

    for name, (errors, change, predicted) in results.items():
        if max(errors) > 1.0e-3 or abs(change / predicted - 1.0) > 0.1:
            raise RuntimeError("{}: the sensitivities are wrong".format(name))
