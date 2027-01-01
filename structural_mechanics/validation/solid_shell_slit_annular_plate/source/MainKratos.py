"""Slit annular plate lifted by a line load: two solid-shell elements compared with a shell element"""
import csv
import os

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

TOTAL_LINE_LOAD = 0.8


class SlitPlateAnalysis(StructuralMechanicsAnalysis):
    """Stores the line load, the vertical displacements of A and B (average of both faces) and the iterations"""

    def Initialize(self):
        super().Initialize()
        self.path = [(0.0, 0.0, 0.0, 0)]

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        structure = self.model["Structure"]
        displacements = []
        for name in ("point_A", "point_B"):
            nodes = structure.GetSubModelPart(name).Nodes
            displacements.append(sum(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for node in nodes) / len(nodes))
        self.path.append((TOTAL_LINE_LOAD * self.time, *displacements, structure.ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER]))


def run(variant):
    with open("ProjectParameters_{}.json".format(variant)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = SlitPlateAnalysis(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis.path


def check(description, value, reference, tolerance):
    """Stops with an error if the relative difference is larger than the tolerance"""
    error = abs(value - reference) / abs(reference)
    print("{}: difference of {:.2g} (at most {:g})".format(description, error, tolerance))
    if not error <= tolerance:
        raise RuntimeError("{}: {} instead of {}".format(description, value, reference))


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    os.chdir(os.path.dirname(os.path.abspath(__file__)))

    paths = {variant: run(variant) for variant in ("shell", "ssolag", "sprism")}

    print("\n{:>8} {:>6} {:>12} {:>14} {:>14}".format("element", "steps", "iterations", "u_z of A", "u_z of B"))
    for variant, path in paths.items():
        print("{:>8} {:>6} {:>12} {:>14.4f} {:>14.4f}".format(variant, len(path) - 1, sum(row[3] for row in path), *path[-1][1:3]))
        with open("path_{}.csv".format(variant), "w", newline="") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(["line_load", "displacement_A", "displacement_B", "iterations"])
            writer.writerows(path)

    print()
    for variant in ("ssolag", "sprism"):
        for point, value, reference in zip("AB", paths[variant][-1][1:3], paths["shell"][-1][1:3]):
            check("{}: displacement of {} against the shell".format(variant, point), value, reference, 0.02)
