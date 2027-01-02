import time

import KratosMultiphysics

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


class AnalysisWithIterations(StructuralMechanicsAnalysis):
    """Counts the iterations of all the steps and measures the time of the solution."""
    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.number_of_iterations = 0

    def RunSolutionLoop(self):
        start_time = time.perf_counter()
        super().RunSolutionLoop()
        self.solution_time = time.perf_counter() - start_time

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.number_of_iterations += self.model["Structure"].ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER]


def Run(parameters_file_name):
    with open(parameters_file_name, 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    analysis = AnalysisWithIterations(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis


def RelativeDifference(model_part, reference):
    """Relative L2 difference of the displacements in the nodes of the model part."""
    difference, norm = 0.0, 0.0
    for node in model_part.Nodes:
        value = node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
        expected = reference.Nodes[node.Id].GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
        difference += sum((a - b) ** 2 for a, b in zip(value, expected))
        norm += sum(b ** 2 for b in expected)
    return (difference / norm) ** 0.5


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    full = Run("ProjectParameters_full_model.json")
    reduced = Run("ProjectParameters.json")

    for name, analysis in {"Full model" : full, "Superelement" : reduced}.items():
        model_part = analysis.model["Structure"]
        tip_displacement = min(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT_Z) for node in model_part.GetSubModelPart("Tip").Nodes)
        print(f"{name:<13}: {3 * model_part.NumberOfNodes():6d} DOFs, {analysis.number_of_iterations} iterations, "
              f"tip displacement {tip_displacement:.6f} m, solution {analysis.solution_time:.1f} s")

    builder_and_solver = reduced._GetSolver()._GetBuilderAndSolver()
    print(f"Reductions of the stand: {builder_and_solver.GetNumberOfReductions()}")
    print(f"Difference of the displacements in the strip: {RelativeDifference(reduced.model['Structure'], full.model['Structure']):.1e}")
    print(f"Difference of the displacements in the stand: {RelativeDifference(reduced.model['Stand'], full.model['Structure']):.1e}")
