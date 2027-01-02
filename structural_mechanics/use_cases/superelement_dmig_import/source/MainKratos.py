import KratosMultiphysics

from KratosMultiphysics.StructuralMechanicsApplication import superelement_io
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


class AnalysisWithHistory(StructuralMechanicsAnalysis):
    """Saves the displacement of a node at the top of the first column, which is on the interface."""
    def Initialize(self):
        super().Initialize()
        self.history = []
        first_column = [node for node in self.model["Structure.StructureBody"].Nodes if node.X < 1.0]
        self.node = max(first_column, key=lambda node: (round(node.Z, 6), round(node.X, 6), round(node.Y, 6)))

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        displacement = self.node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)
        self.history.append([self.time, displacement[0], displacement[2]])


def Run(parameters_file_name, superelement_type=None):
    with open(parameters_file_name, 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    if superelement_type is not None:
        superelements = parameters["solver_settings"]["builder_and_solver_settings"]["superelement_settings"]["superelements"]
        superelements[0]["type"].SetString(superelement_type)
    analysis = AnalysisWithHistory(KratosMultiphysics.Model(), parameters)
    analysis.Run()
    return analysis


def RelativeDifference(analysis, reference):
    """Relative L2 difference of the histories."""
    pairs = [(a, b) for row, row_reference in zip(analysis.history, reference.history, strict=True) for a, b in zip(row[1:], row_reference[1:])]
    return (sum((a - b) ** 2 for a, b in pairs) / sum(b ** 2 for _, b in pairs)) ** 0.5


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    # 1. The one who has the mesh of the deck reduces it and writes the matrices
    craig_bampton = Run("ProjectParameters_reduction.json")
    superelement_data = craig_bampton._GetSolver()._GetBuilderAndSolver().GetSuperelementData("Deck")
    superelement_io.WriteDMIG("deck.pch", superelement_data)
    print(f"deck.pch has {superelement_data.NumberOfDofs()} DOFs, {superelement_data.NumberOfModes()} of them are modes")

    # 2. The one who gets the file only needs the mesh of the columns
    imported = Run("ProjectParameters.json")

    # For the comparison: the full model, and a static condensation of the deck
    full = Run("ProjectParameters_full_model.json")
    guyan = Run("ProjectParameters_reduction.json", "guyan")

    print(f"Imported against Craig-Bampton: {RelativeDifference(imported, craig_bampton):.1e}")
    print(f"Imported against full model:    {RelativeDifference(imported, full):.1e}")
    print(f"Guyan against full model:       {RelativeDifference(guyan, full):.1e}")

    with open("history.csv", 'w') as output_file:
        output_file.write("time,full_x,full_z,imported_x,imported_z,guyan_x,guyan_z\n")
        for rows in zip(full.history, imported.history, guyan.history):
            output_file.write(",".join(f"{value:.9e}" for value in [rows[0][0]] + [v for row in rows for v in row[1:]]) + "\n")
