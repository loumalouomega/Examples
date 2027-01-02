import math

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanics

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


def ComputeFrequencies(parameters_file_name, number_of_modes=None):
    """Runs the analysis and returns the first frequencies in Hz. With 0 modes it is a Guyan reduction."""
    with open(parameters_file_name, 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    if number_of_modes is not None:
        superelement = parameters["solver_settings"]["builder_and_solver_settings"]["superelement_settings"]["superelements"][0]
        if number_of_modes == 0:
            superelement["type"].SetString("guyan")
        else:
            superelement["craig_bampton"]["number_of_modes"].SetInt(number_of_modes)

    model = KratosMultiphysics.Model()
    StructuralMechanicsAnalysis(model, parameters).Run()
    eigenvalues = model["Structure"].ProcessInfo[StructuralMechanics.EIGENVALUE_VECTOR]
    return [value ** 0.5 / (2.0 * math.pi) for value in eigenvalues]


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    reference = ComputeFrequencies("ProjectParameters_full_model.json")
    print("Full model, frequencies [Hz]:       " + "".join(f"{f:10.3f}" for f in reference))

    for number_of_modes in [0, 2, 3, 4, 5, 6, 8, 10, 15, 20]:
        frequencies = ComputeFrequencies("ProjectParameters.json", number_of_modes)
        name = "Guyan" if number_of_modes == 0 else f"Craig-Bampton, {number_of_modes} modes"
        print(f"{name + ', error [%]:':<36}" + "".join(f"{100.0 * (f / f_full - 1.0):10.4f}" for f, f_full in zip(frequencies, reference)))
