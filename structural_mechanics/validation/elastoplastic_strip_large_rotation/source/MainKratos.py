"""Elastoplastic strip bent in both directions by a follower pressure: Updated and Total Lagrangian elements in 2D and 3D"""
import csv
import os

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.ConstitutiveLawsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

from generate_mesh import WIDTH

VARIANTS = ("2d_total_lagrangian", "2d_updated_lagrangian", "3d_updated_lagrangian", "3d_isotropic_kinematic_law")


class StripAnalysis(StructuralMechanicsAnalysis):
    """Stores the pressure, the displacement of the tip, and the work of the pressure and the stored energy per unit width"""

    def Initialize(self):
        super().Initialize()
        self.structure = self.model["Structure"]
        self.width = WIDTH if self.structure.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] == 3 else 1.0
        # The energy of the law is per unit of initial volume
        self.weights = [element.CalculateOnIntegrationPoints(KratosMultiphysics.INTEGRATION_WEIGHT, self.structure.ProcessInfo)
                        for element in self.structure.Elements]
        self.work = 0.0
        self.forces, self.displacements = {}, {}
        self.iterations = []
        self.path = [(0.0, 0.0, 0.0, 0.0, 0.0)]

    def CalculateForces(self):
        """Forces of the pressure in the deformed configuration"""
        forces, rhs = {}, KratosMultiphysics.Vector()
        for condition in self.structure.GetSubModelPart("pressure").Conditions:
            condition.CalculateRightHandSide(rhs, self.structure.ProcessInfo)
            nodes = condition.GetNodes()
            dimension = len(rhs) // len(nodes)
            for i, node in enumerate(nodes):
                force = forces.setdefault(node.Id, [0.0, 0.0, 0.0])
                for d in range(dimension):
                    force[d] += rhs[i * dimension + d]
        return forces

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        process_info = self.structure.ProcessInfo

        # Work of the pressure with the trapezoidal rule
        forces = self.CalculateForces()
        for node_id, force in forces.items():
            displacement = list(self.structure.GetNode(node_id).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT))
            old_force = self.forces.get(node_id, [0.0] * 3)
            old_displacement = self.displacements.get(node_id, [0.0] * 3)
            self.work += sum(0.5 * (force[d] + old_force[d]) * (displacement[d] - old_displacement[d]) for d in range(3))
            self.displacements[node_id] = displacement
        self.forces = forces

        # Elastic and hardening energy
        energy = sum(w * e for element, weights in zip(self.structure.Elements, self.weights)
                     for w, e in zip(weights, element.CalculateOnIntegrationPoints(KratosMultiphysics.STRAIN_ENERGY, process_info)))

        pressure = next(iter(self.structure.GetSubModelPart("pressure").Conditions)).GetValue(KratosMultiphysics.PRESSURE)
        tip = next(iter(self.structure.GetSubModelPart("tip").Nodes)).GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
        self.path.append((pressure, tip[0], tip[1], self.work / self.width, energy / self.width))
        self.iterations.append(process_info[KratosMultiphysics.NL_ITERATION_NUMBER])


def run(variant):
    with open("ProjectParameters_{}.json".format(variant)) as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = StripAnalysis(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis


def check(description, value, reference, tolerance):
    """Stops with an error if the relative difference is larger than the tolerance"""
    error = abs(value - reference) / abs(reference)
    print("{}: difference of {:.2g} (at most {:g})".format(description, error, tolerance))
    if not error <= tolerance:
        raise RuntimeError("{}: {} instead of {}".format(description, value, reference))


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    os.chdir(os.path.dirname(os.path.abspath(__file__)))

    analyses = {variant: run(variant) for variant in VARIANTS}

    print("\n{:>26} {:>26} {:>26} {:>12} {:>16}".format("", "tip at max. pressure [mm]", "tip at the end [mm]", "iterations", "dissipated [mJ/mm]"))
    for variant, analysis in analyses.items():
        path = analysis.path
        peak, end = max(path, key=lambda row: row[0]), path[-1]
        print("{:>26} {:>12.6f} {:>13.6f} {:>12.6f} {:>13.6f} {:>12} {:>16.3f}".format(
            variant, peak[1], peak[2], end[1], end[2], sum(analysis.iterations), end[3] - end[4]))
        with open("path_{}.csv".format(variant), "w", newline="") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(["pressure", "displacement_x", "displacement_y", "work", "energy"])
            writer.writerows(path)

    print()
    reference = analyses["2d_total_lagrangian"].path
    for variant in VARIANTS[1:]:
        for name, column in (("displacement x", 1), ("displacement y", 2), ("work", 3), ("energy", 4)):
            largest = max(abs(row[column]) for row in reference)
            difference = max(abs(row[column] - other[column]) for row, other in zip(analyses[variant].path, reference))
            check("{}: {} against 2d_total_lagrangian".format(variant, name), largest + difference, largest, 1.0e-5)

    # Nothing is dissipated before yielding or during the unloading, and the dissipation never decreases
    dissipation = [row[3] - row[4] for row in reference]
    smallest_increment = min(new - old for old, new in zip(dissipation, dissipation[1:]))
    print("Smallest increment of the dissipated energy: {:.2g} of the total".format(smallest_increment / dissipation[-1]))
    if smallest_increment < -1.0e-3 * dissipation[-1]:
        raise RuntimeError("The dissipated energy decreases")
