import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

"""
Rubber seal squeezed in a groove, which is heated and cooled afterwards. The results are the forces on the lid and the wall
"""

class SealAnalysis(StructuralMechanicsAnalysis):
    """Stores the time, the temperature and the forces per unit of length of each step"""

    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.results = []

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        lid = self.model["Structure.Lid"]
        wall = self.model["Structure.Wall"]
        temperature = next(iter(lid.Nodes)).GetSolutionStepValue(KratosMultiphysics.TEMPERATURE)
        # A quarter of the section is modelled. The lid is in contact with two quarters, as each wall
        lid_force = -2.0 * sum(node.GetSolutionStepValue(KratosMultiphysics.REACTION_Y) for node in lid.Nodes)
        wall_force = -2.0 * sum(node.GetSolutionStepValue(KratosMultiphysics.REACTION_X) for node in wall.Nodes)
        self.results.append((self.time, temperature, lid_force, wall_force))

if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)

    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    simulation = SealAnalysis(KratosMultiphysics.Model(), parameters)
    simulation.Run()

    print("\nTime  Temperature  Force on the lid [N/mm]  Force on the wall [N/mm]")
    for time, temperature, lid_force, wall_force in simulation.results[3::4]:
        print(f"{time:4.1f}  {temperature:11.1f}  {lid_force:23.3f}  {wall_force:24.3f}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("The figure is not created because matplotlib is not available")
    else:
        heating = [values for values in simulation.results if 1.0 - 1.0e-6 < values[0] < 2.0 + 1.0e-6]
        cooling = [values for values in simulation.results if values[0] > 2.0 - 1.0e-6]
        figure, axes = plt.subplots(figsize=(7.0, 4.5))
        for name, column, color in (("Lid", 2, "#257de0"), ("Wall", 3, "#f47230")):
            axes.plot([values[1] for values in heating], [values[column] for values in heating], color=color, label=name + ", heating")
            axes.plot([values[1] for values in cooling], [values[column] for values in cooling], "o", color=color, markersize=4, label=name + ", cooling")
        axes.set_xlabel("Temperature [°C]")
        axes.set_ylabel("Contact force [N/mm]")
        axes.grid(alpha=0.3)
        axes.legend()
        figure.savefig("contact_forces.png", dpi=150, bbox_inches="tight")
