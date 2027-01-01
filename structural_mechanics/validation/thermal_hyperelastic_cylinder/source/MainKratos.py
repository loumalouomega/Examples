import json
import math

import KratosMultiphysics
import KratosMultiphysics.ConstitutiveLawsApplication
from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis

"""
Thick cylinder in plane strain with a hot inner surface. The heat conduction and the finite thermal strains are compared
with the solution of the radial equilibrium (one dimension), and with the formula for small strains.
"""

INNER_RADIUS = 10.0 # mm
OUTER_RADIUS = 20.0 # mm

with open("StructuralMaterials.json", 'r') as materials_file:
    MATERIAL = json.load(materials_file)["properties"][0]["Material"]["Variables"]
YOUNG_MODULUS = MATERIAL["YOUNG_MODULUS"] # MPa
POISSON_RATIO = MATERIAL["POISSON_RATIO"]
EXPANSION_COEFFICIENT = MATERIAL["THERMAL_EXPANSION_COEFFICIENT"]
REFERENCE_TEMPERATURE = MATERIAL["REFERENCE_TEMPERATURE"]

def CauchyStresses(radial, hoop, temperature):
    """Radial and hoop Cauchy stresses of the thermal Neo-Hookean law in plane strain"""
    mu = YOUNG_MODULUS / (2.0 * (1.0 + POISSON_RATIO))
    lame = YOUNG_MODULUS * POISSON_RATIO / ((1.0 + POISSON_RATIO) * (1.0 - 2.0 * POISSON_RATIO))
    thermal = math.exp(EXPANSION_COEFFICIENT * (temperature - REFERENCE_TEMPERATURE))
    elastic_jacobian = radial * hoop / thermal**3
    return [(mu * ((stretch / thermal)**2 - 1.0) + lame * math.log(elastic_jacobian)) / elastic_jacobian for stretch in (radial, hoop)]

def Secant(function, first, second):
    """Root of a function of one variable"""
    first_value, second_value = function(first), function(second)
    for _ in range(50):
        if abs(second - first) < 1.0e-12 * abs(second) or second_value == first_value:
            break
        first, first_value, second = second, second_value, second - second_value * (second - first) / (second_value - first_value)
        second_value = function(second)
    return second

class RadialSolution:
    """Integrates the equilibrium from the inner surface, and finds the inner radius that leaves the outer surface without stress"""

    def __init__(self, inner_temperature, number_of_steps=200):
        self.inner_temperature = inner_temperature
        self.number_of_steps = number_of_steps
        self.outer_radius = OUTER_RADIUS
        # The temperatures depend on the deformed outer radius
        self.outer_radius = Secant(lambda radius: self.Solve(radius)[-1][0] - radius, OUTER_RADIUS, 1.05 * OUTER_RADIUS)
        self.points = self.Solve(self.outer_radius)

    def Solve(self, outer_radius):
        self.outer_radius = outer_radius
        inner_radius = Secant(lambda radius: self.Integrate(radius)[-1][1], INNER_RADIUS, 1.01 * INNER_RADIUS)
        return self.Integrate(inner_radius)

    def Integrate(self, inner_radius):
        """Midpoint rule for the radius r and the radial stress s: dr/dR = l and ds/dR = (s_hoop - s) l / r, where l is the radial stretch"""
        def Rates(undeformed_radius, radius, stress):
            # Steady heat conduction in the deformed cylinder
            factor = math.log(radius / inner_radius) / math.log(self.outer_radius / inner_radius)
            temperature = self.inner_temperature + factor * (REFERENCE_TEMPERATURE - self.inner_temperature)
            hoop = radius / undeformed_radius
            radial = Secant(lambda stretch: CauchyStresses(stretch, hoop, temperature)[0] - stress, 1.0, 1.01)
            hoop_stress = CauchyStresses(radial, hoop, temperature)[1]
            return radial, (hoop_stress - stress) * radial / radius, hoop_stress

        step = (OUTER_RADIUS - INNER_RADIUS) / self.number_of_steps
        radius, stress = inner_radius, 0.0
        points = []
        for i in range(self.number_of_steps + 1):
            undeformed_radius = INNER_RADIUS + i * step
            radius_rate, stress_rate, hoop_stress = Rates(undeformed_radius, radius, stress)
            points.append((radius, stress, hoop_stress))
            radius_rate, stress_rate, _ = Rates(undeformed_radius + 0.5 * step, radius + 0.5 * step * radius_rate, stress + 0.5 * step * stress_rate)
            radius += step * radius_rate
            stress += step * stress_rate
        return points

def SmallStrainHoopStress(radius, inner_temperature):
    """Timoshenko and Goodier, Theory of Elasticity"""
    ratio = math.log(OUTER_RADIUS / INNER_RADIUS)
    factor = YOUNG_MODULUS * EXPANSION_COEFFICIENT * (inner_temperature - REFERENCE_TEMPERATURE) / (2.0 * (1.0 - POISSON_RATIO) * ratio)
    return factor * (1.0 - math.log(OUTER_RADIUS / radius) - INNER_RADIUS**2 / (OUTER_RADIUS**2 - INNER_RADIUS**2) * (1.0 + (OUTER_RADIUS / radius)**2) * ratio)

class CylinderAnalysis(ConvectionDiffusionAnalysis):
    """Stores the inner temperature and the radii, and the hoop stresses of the last step"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.radii = []

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        values = [next(iter(self.model["ThermalModelPart.InnerSurface"].Nodes)).GetSolutionStepValue(KratosMultiphysics.TEMPERATURE)]
        for name in ("Structure.InnerSurface", "Structure.OuterSurface"):
            radii = [math.hypot(node.X, node.Y) for node in self.model[name].Nodes]
            values.append(sum(radii) / len(radii))
        self.radii.append(values)

    def HoopStresses(self):
        """Deformed radius and hoop stress in the centre of the elements"""
        model_part = self.model["Structure"]
        values = []
        for element in model_part.Elements:
            center = element.GetGeometry().Center()
            radius = math.hypot(center.X, center.Y)
            cosine, sine = center.X / radius, center.Y / radius
            stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)
            stress = [sum(stress[i] for stress in stresses) / len(stresses) for i in range(3)]
            values.append((radius, stress[0] * sine**2 + stress[1] * cosine**2 - 2.0 * stress[2] * sine * cosine))
        return sorted(values)

if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    simulation = CylinderAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()

    # The heat conduction is solved in the geometry of the previous step, so the last steps keep the temperature
    temperature, inner_radius, outer_radius = simulation.radii[-1]
    reference = RadialSolution(temperature)
    print(f"\nInner temperature: {temperature:.1f}")
    print(f"Inner radius [mm]: {inner_radius:.5f} (reference {reference.points[0][0]:.5f})")
    print(f"Outer radius [mm]: {outer_radius:.5f} (reference {reference.points[-1][0]:.5f})")
    stresses = simulation.HoopStresses()
    print(f"Hoop stress [MPa]: from {stresses[0][1]:.4f} to {stresses[-1][1]:.4f} in the first and last elements (reference {reference.points[0][2]:.4f} and {reference.points[-1][2]:.4f} in the surfaces)")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("The figure is not created because matplotlib is not available")
    else:
        undeformed_radii = [INNER_RADIUS + 0.1 * i for i in range(101)]
        figure, axes = plt.subplots(figsize=(7.0, 4.5))
        axes.plot([point[0] for point in reference.points], [point[2] for point in reference.points], color="#257de0", label="Radial solution, finite strains")
        axes.plot(undeformed_radii, [SmallStrainHoopStress(radius, temperature) for radius in undeformed_radii], "--", color="#f47230", label="Small strains")
        axes.plot([value[0] for value in stresses[::96]], [value[1] for value in stresses[::96]], "o", color="#191919", markersize=4, label="Kratos")
        axes.set_xlabel("Deformed radius [mm]")
        axes.set_ylabel("Hoop Cauchy stress [MPa]")
        axes.grid(alpha=0.3)
        axes.legend()
        figure.savefig("hoop_stress.png", dpi=150, bbox_inches="tight")
