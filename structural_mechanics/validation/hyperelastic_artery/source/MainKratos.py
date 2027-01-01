import json
import math

import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Axial extension and inflation of a two-layer artery with the Holzapfel-Gasser-Ogden law, compared with the semi-analytical
solution of the incompressible tube. The units are mm and kPa.
"""

INNER_RADIUS = 0.71
INTERFACE_RADIUS = 0.97
OUTER_RADIUS = 1.1
AXIAL_STRETCH = 1.7
MMHG = 0.133322 # kPa

class IncompressibleTube:
    """Radial equilibrium of the tube, with the inner radius as the only unknown"""

    def __init__(self, axial_stretch):
        self.axial_stretch = axial_stretch
        with open("StructuralMaterials.json", 'r') as materials_file:
            self.layers = [layer["Material"]["Variables"] for layer in json.load(materials_file)["properties"]]

    def StressDifference(self, radius, inner_radius):
        """Difference between the hoop and the radial Cauchy stresses, in the undeformed radius"""
        layer = self.layers[0 if radius < INTERFACE_RADIUS else 1]
        hoop = self.Radius(radius, inner_radius) / radius
        radial = 1.0 / (hoop * self.axial_stretch)
        _, sine, cosine = layer["FIBER_DIRECTION_1"]
        fibre = max((hoop * cosine)**2 + (self.axial_stretch * sine)**2 - 1.0, 0.0)
        return 2.0 * layer["C10"] * (hoop**2 - radial**2) + 4.0 * layer["HGO_K1"] * fibre * math.exp(layer["HGO_K2"] * fibre**2) * (hoop * cosine)**2

    def Radius(self, radius, inner_radius):
        """Deformed radius, from the conservation of volume"""
        return math.sqrt(inner_radius**2 + (radius**2 - INNER_RADIUS**2) / self.axial_stretch)

    def RadialStress(self, radius, inner_radius, number_of_intervals=100):
        """Integral of the radial equilibrium from the outer surface, which is free, to the undeformed radius"""
        stress = 0.0
        limits = [radius, OUTER_RADIUS] if radius >= INTERFACE_RADIUS else [radius, INTERFACE_RADIUS, OUTER_RADIUS]
        for begin, end in zip(limits[:-1], limits[1:]):
            step = (end - begin) / number_of_intervals
            for i in range(number_of_intervals):
                point = begin + (i + 0.5) * step
                stress -= step * self.StressDifference(point, inner_radius) * point / (self.axial_stretch * self.Radius(point, inner_radius)**2)
        return stress

    def InnerRadius(self, pressure):
        lower, upper = 0.3, 2.5
        while upper - lower > 1.0e-9:
            middle = 0.5 * (lower + upper)
            if -self.RadialStress(INNER_RADIUS, middle) < pressure:
                lower = middle
            else:
                upper = middle
        return middle

class ArteryAnalysis(StructuralMechanicsAnalysis):
    """Stores the inner radius for each pressure"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.results = []

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        if self.time > 1.0 - 1.0e-6: # The axial extension has finished
            pressure = next(iter(self.model["Structure.InnerSurface"].Conditions)).GetValue(KratosMultiphysics.POSITIVE_FACE_PRESSURE)
            radii = [math.hypot(node.X, node.Y) for node in self.model["Structure.InnerSurface"].Nodes]
            self.results.append((pressure, sum(radii) / len(radii)))

def HoopStresses(model_part):
    """Deformed radius and hoop stress of the integration points"""
    values = []
    for element in model_part.Elements:
        coordinates = element.CalculateOnIntegrationPoints(KratosMultiphysics.INTEGRATION_COORDINATES, model_part.ProcessInfo)
        stresses = element.CalculateOnIntegrationPoints(KratosMultiphysics.CAUCHY_STRESS_VECTOR, model_part.ProcessInfo)
        for point, stress in zip(coordinates, stresses):
            radius = math.hypot(point[0], point[1])
            cosine, sine = point[0] / radius, point[1] / radius
            values.append((radius, stress[0] * sine**2 + stress[1] * cosine**2 - 2.0 * stress[3] * sine * cosine))
    return sorted(values)

if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = ArteryAnalysis(model, parameters)
    simulation.Run()

    exact = IncompressibleTube(AXIAL_STRETCH)
    print("\nPressure [mmHg]  Inner radius [mm]  Exact [mm]")
    for pressure, radius in simulation.results:
        print(f"{pressure / MMHG:15.1f}  {radius:17.5f}  {exact.InnerRadius(pressure):10.5f}")

    # Hoop stress through the wall with the last pressure
    final_pressure = simulation.results[-1][0]
    exact_inner_radius = exact.InnerRadius(final_pressure)
    undeformed_radii = [INNER_RADIUS + (OUTER_RADIUS - INNER_RADIUS) * (i + 0.5) / 300 for i in range(300)]
    exact_profile = [(exact.Radius(radius, exact_inner_radius), exact.RadialStress(radius, exact_inner_radius) + exact.StressDifference(radius, exact_inner_radius)) for radius in undeformed_radii]
    profile = HoopStresses(model["Structure"])

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("The figure is not created because matplotlib is not available")
    else:
        figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.5))
        pressures = [pressure for pressure, _ in simulation.results]
        axes[0].plot([exact.InnerRadius(pressure) for pressure in pressures], [pressure / MMHG for pressure in pressures], color="#257de0", label="Semi-analytical")
        axes[0].plot([radius for _, radius in simulation.results], [pressure / MMHG for pressure in pressures], "o", color="#191919", markersize=4, label="Kratos")
        axes[0].set_xlabel("Inner radius [mm]")
        axes[0].set_ylabel("Pressure [mmHg]")
        axes[1].plot(*zip(*exact_profile), color="#257de0", label="Semi-analytical")
        axes[1].plot(*zip(*profile), ".", color="#191919", markersize=4, label="Kratos, all the integration points")
        axes[1].set_xlabel("Deformed radius [mm]")
        axes[1].set_ylabel(f"Hoop Cauchy stress at {final_pressure / MMHG:.0f} mmHg [kPa]")
        for axis in axes:
            axis.grid(alpha=0.3)
            axis.legend()
        figure.savefig("artery.png", dpi=150, bbox_inches="tight")
