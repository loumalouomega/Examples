"""Hinged cylindrical panel with snap-back: two solid-shell elements compared with a shell element"""
import csv
import os

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

FINAL_DEFLECTION = 30.0 # [mm]


class HingedPanelAnalysis(StructuralMechanicsAnalysis):
    """Stores the equilibrium path (deflections of A and B, total load) until the final deflection of A"""

    def Initialize(self):
        super().Initialize()
        self.path = [(0.0, 0.0, 0.0)]

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        structure = self.model["Structure"]
        deflections = [-node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z)
                       for name in ("point_A", "point_B") for node in structure.GetSubModelPart(name).Nodes]
        quarter_load = sum(condition.GetValue(StructuralMechanicsApplication.POINT_LOAD)[2]
                           for condition in structure.GetSubModelPart("load").Conditions)
        self.path.append((*deflections, -4.0 * quarter_load))

    def KeepAdvancingSolutionLoop(self):
        return super().KeepAdvancingSolutionLoop() and self.path[-1][0] < FINAL_DEFLECTION


def run(variant):
    with open("ProjectParameters_{}.json".format(variant)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = HingedPanelAnalysis(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis.path


def limit_points(path):
    """Loads of the limit points, and how much the loaded point moves backwards"""
    loads = [point[2] for point in path]
    first = next(i for i in range(1, len(loads) - 1) if loads[i] > loads[i + 1])
    last = min(range(first, len(loads)), key=lambda i: loads[i])
    snap_back, highest = 0.0, 0.0
    for deflection, _, _ in path:
        highest = max(highest, deflection)
        snap_back = max(snap_back, highest - deflection)
    return loads[first], loads[last], snap_back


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

    print("\n{:>8} {:>6} {:>16} {:>16} {:>14}".format("element", "steps", "upper limit [N]", "lower limit [N]", "snap-back [mm]"))
    for variant, path in paths.items():
        print("{:>8} {:>6} {:>16.1f} {:>16.1f} {:>14.2f}".format(variant, len(path) - 1, *limit_points(path)))
        with open("path_{}.csv".format(variant), "w", newline="") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(["deflection_A", "deflection_B", "load"])
            writer.writerows(path)

    print()
    reference = limit_points(paths["shell"])
    for variant in ("ssolag", "sprism"):
        for name, value, expected, tolerance in zip(("upper limit", "lower limit", "snap-back"), limit_points(paths[variant]), reference, (0.02, 0.08, 0.08)):
            check("{}: {} against the shell".format(variant, name), value, expected, tolerance)
