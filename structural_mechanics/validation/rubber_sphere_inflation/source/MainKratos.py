"""Inflation of a thick rubber sphere, compared with the closed-form solution of an incompressible neo-Hookean material"""
import csv
import math
import os

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.ConstitutiveLawsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from generate_mesh import INNER_RADIUS, OUTER_RADIUS

SHEAR_MODULUS = 1.0 / (2.0 * (1.0 + 0.4999)) # Young's modulus of 1 MPa
FINAL_STRETCH = 2.75 # Of the inner radius


def exact_pressure(stretch):
    """Pressure for a stretch of the inner radius. The volume of the material does not change"""
    outer_stretch = (1.0 + (stretch**3 - 1.0) * (INNER_RADIUS / OUTER_RADIUS)**3)**(1.0 / 3.0)
    integral = lambda s: 1.0 / s + 0.25 / s**4
    return 2.0 * SHEAR_MODULUS * (integral(outer_stretch) - integral(stretch))


class SphereAnalysis(StructuralMechanicsAnalysis):
    """Stores the stretch of the inner radius, the pressure and the iterations"""

    def Initialize(self):
        super().Initialize()
        self.path = []

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        nodes = self.model["Structure.inner_face"].Nodes
        stretches = [math.sqrt(node.X**2 + node.Y**2 + node.Z**2) / INNER_RADIUS for node in nodes]
        pressure = next(iter(nodes)).GetSolutionStepValue(KratosMultiphysics.NEGATIVE_FACE_PRESSURE)
        iterations = self.model["Structure"].ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER]
        self.path.append((sum(stretches) / len(stretches), pressure, iterations))

    def KeepAdvancingSolutionLoop(self):
        return super().KeepAdvancingSolutionLoop() and not (self.path and self.path[-1][0] > FINAL_STRETCH)


def run(variant):
    with open("ProjectParameters_{}.json".format(variant)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = SphereAnalysis(KratosMultiphysics.Model(), parameters)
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

    paths = {variant: run(variant) for variant in ("load_control", "arc_length")}

    for variant, path in paths.items():
        print("\n{}\n{:>10} {:>16} {:>16} {:>10} {:>11}".format(variant, "stretch", "pressure [kPa]", "exact [kPa]", "error [%]", "iterations"))
        for stretch, pressure, iterations in path:
            exact = exact_pressure(stretch)
            print("{:>10.4f} {:>16.4f} {:>16.4f} {:>10.3f} {:>11}".format(stretch, 1.0e3 * pressure, 1.0e3 * exact, 100.0 * (pressure / exact - 1.0), iterations))
        with open("path_{}.csv".format(variant), "w", newline="") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(["stretch", "pressure", "iterations"])
            writer.writerows(path)

    print()
    for variant, path in paths.items():
        worst = max(path, key=lambda row: abs(row[1] / exact_pressure(row[0]) - 1.0))
        check("{}: largest error of the pressure".format(variant), worst[1], exact_pressure(worst[0]), 0.005)
    check("arc_length: largest pressure", max(row[1] for row in paths["arc_length"]), max(exact_pressure(1.0 + 0.001 * i) for i in range(1000)), 0.005)
