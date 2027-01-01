import json
import math

import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Inflation of a spherical rubber balloon with the generic hyperelastic laws, compared with the exact solution of the
incompressible sphere. The same problem is solved with six strain energies, which have the same initial shear modulus.
"""

INNER_RADIUS = 10.0 # mm
OUTER_RADIUS = 11.0 # mm
BULK_MODULUS = 10000.0 # MPa

# The moduli are in MPa
MATERIALS = {
    "NeoHookeanDecoupled" : {"C10" : 0.21125},
    "MooneyRivlin"        : {"C10" : 0.18484375, "C01" : 0.02640625},
    "Yeoh"                : {"C10" : 0.21125, "C20" : -2.0e-3, "C30" : 4.0e-5},
    "Gent"                : {"SHEAR_MODULUS" : 0.4225, "GENT_JM" : 80.0},
    "ArrudaBoyce"         : {"SHEAR_MODULUS" : 0.4225 / (1.0 + 3.0 / (5.0 * 5.0**2) + 99.0 / (175.0 * 5.0**4) + 513.0 / (875.0 * 5.0**6) + 42039.0 / (67375.0 * 5.0**8)),
                             "ARRUDA_BOYCE_LOCKING_STRETCH" : 5.0},
    "Ogden"               : {"OGDEN_MU" : [0.4095, 0.003, 0.01], "OGDEN_ALPHA" : [1.3, 5.0, -2.0]}
}

def EnergyDerivative(potential, parameters, stretch):
    """Derivative of the strain energy W(l^-2, l, l) with respect to the hoop stretch l"""
    if potential == "Ogden":
        return sum(4.0 * mu / alpha * (stretch**(alpha - 1.0) - stretch**(-2.0 * alpha - 1.0)) for mu, alpha in zip(parameters["OGDEN_MU"], parameters["OGDEN_ALPHA"]))

    i1 = 2.0 * stretch**2 + stretch**-4
    di1 = 4.0 * (stretch - stretch**-5)
    di2 = 4.0 * (stretch**3 - stretch**-3)
    if potential == "Gent":
        return 0.5 * parameters["SHEAR_MODULUS"] * di1 / (1.0 - (i1 - 3.0) / parameters["GENT_JM"])
    if potential == "ArrudaBoyce":
        coefficients = (1.0 / 2.0, 1.0 / 20.0, 11.0 / 1050.0, 19.0 / 7000.0, 519.0 / 673750.0)
        limit = parameters["ARRUDA_BOYCE_LOCKING_STRETCH"]
        return parameters["SHEAR_MODULUS"] * di1 * sum((i + 1) * c * (i1 / limit**2)**i for i, c in enumerate(coefficients))
    return (parameters["C10"] + 2.0 * parameters.get("C20", 0.0) * (i1 - 3.0) + 3.0 * parameters.get("C30", 0.0) * (i1 - 3.0)**2) * di1 + parameters.get("C01", 0.0) * di2

def ExactPressure(potential, parameters, inner_stretch, number_of_intervals=200):
    """Pressure of the incompressible sphere, p = int W'(l) / (l^3 - 1) dl between the stretches of the outer and the inner surfaces"""
    outer_stretch = (1.0 + (INNER_RADIUS / OUTER_RADIUS)**3 * (inner_stretch**3 - 1.0))**(1.0 / 3.0)
    step = (inner_stretch - outer_stretch) / number_of_intervals
    pressure = 0.0
    for i in range(number_of_intervals): # Two Gauss points in each interval
        for point in (0.5 - 0.5 / math.sqrt(3.0), 0.5 + 0.5 / math.sqrt(3.0)):
            stretch = outer_stretch + (i + point) * step
            pressure += 0.5 * step * EnergyDerivative(potential, parameters, stretch) / (stretch**3 - 1.0)
    return pressure

class BalloonAnalysis(StructuralMechanicsAnalysis):
    """Stores the pressure for each stretch of the inner surface"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.results = []
        self.increments = {}
        self.last_delta_time = 1.0

    def ApplyBoundaryConditions(self):
        """The initial guess extrapolates the last increment, as the imposed displacement is larger than the thickness of the wall"""
        model_part = self.model["Structure"]
        delta_time = model_part.ProcessInfo[KratosMultiphysics.DELTA_TIME]
        for node in model_part.Nodes:
            if node.Id in self.increments:
                node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, 1) + delta_time / self.last_delta_time * self.increments[node.Id])
        self.last_delta_time = delta_time
        super().ApplyBoundaryConditions()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        for node in self.model["Structure"].Nodes:
            self.increments[node.Id] = node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT) - node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, 1)

        inner_stretch = 1.0 + self.time
        radius = inner_stretch * INNER_RADIUS
        radial_force = 0.0
        for node in self.model["Structure.InnerSurface"].Nodes:
            reaction = node.GetSolutionStepValue(KratosMultiphysics.REACTION)
            radial_force += (reaction[0] * node.X + reaction[1] * node.Y) / radius
        self.results.append((inner_stretch, radial_force / (2.0 * math.pi * radius**2))) # It is half of the sphere

def Solve(potential, material):
    with open("StructuralMaterials.json", 'r') as materials_file:
        materials = json.load(materials_file)
    materials["properties"][0]["Material"]["constitutive_law"]["potential"] = potential
    materials["properties"][0]["Material"]["Variables"] = {**material, "BULK_MODULUS" : BULK_MODULUS}
    with open("StructuralMaterials_" + potential + ".json", 'w') as materials_file:
        json.dump(materials, materials_file, indent=4)

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())
    parameters["solver_settings"]["material_import_settings"]["materials_filename"].SetString("StructuralMaterials_" + potential + ".json")
    parameters["output_processes"]["vtk_output"][0]["Parameters"]["output_path"].SetString("vtk_output_" + potential)

    simulation = BalloonAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()
    return simulation.results

if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    results = {potential : Solve(potential, material) for potential, material in MATERIALS.items()}

    print("\nPressure [MPa] and difference with the exact solution")
    for potential, values in results.items():
        errors = [abs(pressure / ExactPressure(potential, MATERIALS[potential], stretch) - 1.0) for stretch, pressure in values]
        peak_stretch, peak_pressure = max((value for value in values if value[0] < 2.0), key=lambda value: value[1])
        print(f"{potential:20s} first maximum {peak_pressure:.5f} at stretch {peak_stretch:.2f}, last value {values[-1][1]:.5f}, maximum difference {100.0 * max(errors):.3f} %")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("The figure is not created because matplotlib is not available")
    else:
        plt.rcParams["axes.prop_cycle"] = plt.cycler(color=["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"])
        figure, axes = plt.subplots(figsize=(8.0, 5.0))
        for potential, values in results.items():
            stretches = [value[0] for value in values]
            line, = axes.plot(stretches, [1000.0 * ExactPressure(potential, MATERIALS[potential], stretch) for stretch in stretches], label=potential)
            axes.plot(stretches[::4], [1000.0 * value[1] for value in values[::4]], "o", markersize=4, color=line.get_color())
        axes.set_xlabel("Stretch of the inner surface")
        axes.set_ylabel("Pressure [kPa]")
        axes.set_title("Lines: exact solution. Points: Kratos")
        axes.grid(alpha=0.3)
        axes.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
        figure.savefig("pressure.png", dpi=150, bbox_inches="tight")
