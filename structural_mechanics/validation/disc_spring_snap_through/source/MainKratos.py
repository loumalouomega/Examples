"""Snap-through of a disc spring with axisymmetric elements, compared with the formulas of Almen-Laszlo and Curti-Orlando"""
import csv
import math
import os

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from generate_mesh import OUTER_DIAMETER, INNER_DIAMETER, THICKNESS, CONE_HEIGHT

YOUNG_MODULUS = 206000.0
POISSON_RATIO = 0.3
FINAL_DEFLECTION = 2.0 * CONE_HEIGHT # The spring is turned inside out


def almen_laszlo(deflection, factor=1.0 / (1.0 - POISSON_RATIO**2)):
    """The cross-section rotates as a rigid body. The formula of Curti-Orlando is the same with a factor of 1"""
    ratio = OUTER_DIAMETER / INNER_DIAMETER
    k1 = ((ratio - 1.0) / ratio)**2 / ((ratio + 1.0) / (ratio - 1.0) - 2.0 / math.log(ratio)) / math.pi
    s, h = deflection / THICKNESS, CONE_HEIGHT / THICKNESS
    return 4.0 * YOUNG_MODULUS * factor * THICKNESS**4 / (k1 * OUTER_DIAMETER**2) * s * ((h - s) * (h - 0.5 * s) + 1.0)


class DiscSpringAnalysis(StructuralMechanicsAnalysis):
    """Stores the deflection and the total load"""

    def Initialize(self):
        super().Initialize()
        self.path = [(0.0, 0.0)]

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        load_model_part = self.model["Structure.load"]
        node = next(iter(load_model_part.Nodes))
        line_load = next(iter(load_model_part.Conditions)).GetValue(StructuralMechanicsApplication.POINT_LOAD)[1]
        # The load is a force per length of the deformed circumference
        self.path.append((-node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Y), -line_load * 2.0 * math.pi * node.X))

    def KeepAdvancingSolutionLoop(self):
        return super().KeepAdvancingSolutionLoop() and self.path[-1][0] < FINAL_DEFLECTION


def run(variant):
    with open("ProjectParameters_{}.json".format(variant)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = DiscSpringAnalysis(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis.path


def limit_loads(path):
    loads = [load for _, load in path]
    first = next(i for i in range(1, len(loads) - 1) if loads[i] > loads[i + 1])
    return loads[first], min(loads[first:])


def check(description, value, reference, tolerance):
    """Stops with an error if the relative difference is larger than the tolerance"""
    error = abs(value - reference) / abs(reference)
    print("{}: difference of {:.2g} (at most {:g})".format(description, error, tolerance))
    if not error <= tolerance:
        raise RuntimeError("{}: {} instead of {}".format(description, value, reference))


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    os.chdir(os.path.dirname(os.path.abspath(__file__)))

    paths = {variant: run(variant) for variant in ("total_lagrangian", "updated_lagrangian")}
    deflections = [0.01 * FINAL_DEFLECTION * i for i in range(101)]
    paths["almen_laszlo"] = [(s, almen_laszlo(s)) for s in deflections]
    paths["curti_orlando"] = [(s, almen_laszlo(s, 1.0)) for s in deflections]

    print("\n{:>20} {:>6} {:>16} {:>16}".format("", "steps", "upper limit [N]", "lower limit [N]"))
    for name, path in paths.items():
        print("{:>20} {:>6} {:>16.2f} {:>16.2f}".format(name, len(path) - 1, *limit_loads(path)))
        with open("path_{}.csv".format(name), "w", newline="") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(["deflection", "load"])
            writer.writerows(path)

    print()
    for name, total, updated in zip(("upper limit", "lower limit"), limit_loads(paths["total_lagrangian"]), limit_loads(paths["updated_lagrangian"])):
        check("{}: Updated against Total Lagrangian".format(name), updated, total, 1.0e-6)
    check("upper limit: Total Lagrangian against Curti-Orlando", limit_loads(paths["total_lagrangian"])[0], limit_loads(paths["curti_orlando"])[0], 0.04)
