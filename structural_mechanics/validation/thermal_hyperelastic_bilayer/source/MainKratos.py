import json
import math

import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Strip with two layers that curls when it is heated. The curvature is compared with the finite strain solution of the pure
bending, and with the formula of Timoshenko for small strains.
"""

LENGTH = 100.0 # mm
LAYER_THICKNESS = 1.0 # mm, the same for both layers
REFERENCE_TEMPERATURE = 20.0

def Secant(function, first, second):
    """Root of a function of one variable"""
    first_value, second_value = function(first), function(second)
    for _ in range(50):
        if abs(second - first) < 1.0e-12 * abs(second) or second_value == first_value:
            break
        first, first_value, second = second, second_value, second - second_value * (second - first) / (second_value - first_value)
        second_value = function(second)
    return second

class Layer:
    """Thermal Neo-Hookean material in plane stress. It reads the same input as Kratos"""

    def __init__(self, material):
        self.variables = material["Variables"]
        self.tables = {table["output_variable"] : table["data"] for table in material["Tables"].values()}

    def YoungModulus(self, temperature):
        if "YOUNG_MODULUS" not in self.tables:
            return self.variables["YOUNG_MODULUS"]
        data = self.tables["YOUNG_MODULUS"]
        for (begin, first), (end, second) in zip(data[:-1], data[1:]):
            if temperature <= end + 1.0e-9:
                return first + (second - first) * (temperature - begin) / (end - begin)

    def LogarithmicExpansion(self, temperature):
        """Integral of the expansion coefficient. The first point of the table is the reference temperature"""
        if "THERMAL_EXPANSION_COEFFICIENT" not in self.tables:
            return self.variables["THERMAL_EXPANSION_COEFFICIENT"] * (temperature - REFERENCE_TEMPERATURE)
        data = self.tables["THERMAL_EXPANSION_COEFFICIENT"]
        integral = 0.0
        for (begin, first), (end, second) in zip(data[:-1], data[1:]):
            length = max(min(temperature, end) - begin, 0.0)
            integral += length * (first + 0.5 * length * (second - first) / (end - begin))
        return integral

    def Stresses(self, radial, hoop, temperature):
        """Radial and hoop Cauchy stresses multiplied by the stretch of the width, which is the one without normal stress"""
        young, poisson = self.YoungModulus(temperature), self.variables["POISSON_RATIO"]
        mu = young / (2.0 * (1.0 + poisson))
        lame = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
        thermal = math.exp(self.LogarithmicExpansion(temperature))
        radial, hoop = radial / thermal, hoop / thermal # Elastic stretches
        normal = Secant(lambda stretch: mu * (stretch**2 - 1.0) + lame * math.log(radial * hoop * stretch), 1.0, 0.99)
        jacobian = radial * hoop * normal
        return [normal * thermal * (mu * (stretch**2 - 1.0) + lame * math.log(jacobian)) / jacobian for stretch in (radial, hoop)]

class PureBending:
    """Radial equilibrium of the curved strip. The unknowns are the radius of the lower surface and the angle per unit of undeformed length"""

    def __init__(self, layers, temperature, number_of_steps=100):
        self.layers = layers
        self.temperature = temperature
        self.number_of_steps = number_of_steps # In each layer

    def Integrate(self, angle, radius):
        """Midpoint rule for the radius, the radial stress and the moment, from the lower surface. The active layer is the outer one"""
        def Rates(layer, radius, stress):
            hoop = radius * angle
            radial = Secant(lambda stretch: layer.Stresses(stretch, hoop, self.temperature)[0] - stress, 1.0, 1.01)
            hoop_stress = layer.Stresses(radial, hoop, self.temperature)[1]
            return radial, (hoop_stress - stress) * radial / radius, hoop_stress * radius * radial

        step = LAYER_THICKNESS / self.number_of_steps
        stress = moment = 0.0
        for layer in self.layers:
            for _ in range(self.number_of_steps):
                radius_rate, stress_rate, _ = Rates(layer, radius, stress)
                radius_rate, stress_rate, moment_rate = Rates(layer, radius - 0.5 * step * radius_rate, stress - 0.5 * step * stress_rate)
                radius -= step * radius_rate
                stress -= step * stress_rate
                moment += step * moment_rate
        return stress, moment

    def Angle(self, guess):
        """Angle per unit of length without stress in the upper surface and without moment"""
        def OuterRadius(angle):
            return Secant(lambda radius: self.Integrate(angle, radius)[0], 1.01 / angle, 1.02 / angle)
        return Secant(lambda angle: self.Integrate(angle, OuterRadius(angle))[1], guess, 1.01 * guess)

def TimoshenkoCurvature(layers, temperature):
    """Timoshenko, Analysis of bi-metal thermostats (1925), for layers with the same thickness"""
    ratio = layers[0].YoungModulus(temperature) / layers[1].YoungModulus(temperature)
    strain = layers[0].LogarithmicExpansion(temperature) - layers[1].LogarithmicExpansion(temperature)
    return 24.0 * strain / (2.0 * LAYER_THICKNESS * (12.0 + (1.0 + ratio) * (1.0 + 1.0 / ratio)))

class BilayerAnalysis(StructuralMechanicsAnalysis):
    """Stores the angle per unit of undeformed length for each temperature"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.results = []
        self.increments = {}

    def ApplyBoundaryConditions(self):
        """The initial guess extrapolates the last increment, as the strip is slender and the rotations are large"""
        for node in self.model["Structure"].Nodes:
            if node.Id in self.increments:
                node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, 1) + self.increments[node.Id])
        super().ApplyBoundaryConditions()

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        nodes = self.model["Structure"].Nodes
        for node in nodes:
            self.increments[node.Id] = node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT) - node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, 1)
        temperature = next(iter(nodes)).GetSolutionStepValue(KratosMultiphysics.TEMPERATURE)

        # Angle accumulated by the sections between the quarters of the length, far from the free end
        angle = 0.0
        previous = None
        sections = {}
        for node in nodes:
            if 0.25 * LENGTH - 0.1 < node.X0 < 0.75 * LENGTH + 0.1 and node.Y0 in (0.0, 2.0 * LAYER_THICKNESS):
                sections.setdefault(node.X0, {})[node.Y0] = (node.X, node.Y)
        for position in sorted(sections):
            lower, upper = sections[position][0.0], sections[position][2.0 * LAYER_THICKNESS]
            direction = (upper[0] - lower[0], upper[1] - lower[1])
            if previous is not None:
                angle += math.atan2(previous[0] * direction[1] - previous[1] * direction[0], previous[0] * direction[0] + previous[1] * direction[1])
            previous = direction
        self.results.append((temperature, angle / (0.5 * LENGTH)))

if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    simulation = BilayerAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()

    with open("StructuralMaterials.json", 'r') as materials_file:
        layers = [Layer(properties["Material"]) for properties in json.load(materials_file)["properties"]]

    print("\nTemperature  Angle per unit of length [1/mm]  Pure bending  Timoshenko")
    reference = []
    for temperature, angle in simulation.results[3::4]:
        small_strains = TimoshenkoCurvature(layers, temperature)
        reference.append((temperature, PureBending(layers, temperature).Angle(small_strains), small_strains))
        print(f"{temperature:11.1f}  {angle:31.6f}  {reference[-1][1]:12.6f}  {small_strains:10.6f}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("The figure is not created because matplotlib is not available")
    else:
        temperatures = [values[0] for values in reference]
        figure, axes = plt.subplots(figsize=(7.0, 4.5))
        axes.plot(temperatures, [values[1] for values in reference], color="#257de0", label="Pure bending, finite strains")
        axes.plot(temperatures, [values[2] for values in reference], "--", color="#f47230", label="Timoshenko, small strains")
        axes.plot(*zip(*simulation.results[1::2]), "o", color="#191919", markersize=4, label="Kratos")
        axes.set_xlabel("Temperature [°C]")
        axes.set_ylabel("Angle per unit of undeformed length [rad/mm]")
        axes.grid(alpha=0.3)
        axes.legend()
        figure.savefig("curvature.png", dpi=150, bbox_inches="tight")
