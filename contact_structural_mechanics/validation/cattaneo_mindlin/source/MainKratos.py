import json
import sys

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

import analytical_solution

"""
Runs the case and compares the contact tractions of each step with the analytical solution. Usage:

    python3 MainKratos.py [ProjectParameters.json]

The history is saved in results_<problem_name>.json, see plot_results.py
"""

RADIUS = 50.0
FRICTION_COEFFICIENT = 0.5

class CattaneoMindlinAnalysis(StructuralMechanicsAnalysis):
    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.name = parameters["problem_data"]["problem_name"].GetString()
        self.history = []
        solver = self._GetSolver()
        solve_solution_step = solver.SolveSolutionStep
        def SolveSolutionStep(): # The contact solvers do not stop the analysis when a step does not converge
            self.converged = solve_solution_step()
            return self.converged
        solver.SolveSolutionStep = SolveSolutionStep

    def _GetTractions(self):
        """Normal (positive in compression) and tangent tractions that the cylinder applies over the block, in the nodes of the cylinder"""
        model_part = self.model["Structure"]
        nodes = sorted(model_part.GetSubModelPart("Cylinder_Contact").Nodes, key = lambda node: node.X0)
        x = [node.X0 for node in nodes]
        # The values are the tractions over the slave side, the cylinder
        if model_part.HasNodalSolutionStepVariable(CSMA.UZAWA_NORMAL_MULTIPLIER):
            p = [- node.GetSolutionStepValue(CSMA.UZAWA_NORMAL_MULTIPLIER) for node in nodes]
            q = [- node.GetSolutionStepValue(CSMA.UZAWA_TANGENT_MULTIPLIER_X) for node in nodes]
        elif model_part.HasNodalSolutionStepVariable(KM.VECTOR_LAGRANGE_MULTIPLIER):
            factor = model_part.ProcessInfo[KM.SCALE_FACTOR]
            p = [factor * node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER_Y) for node in nodes]
            q = [- factor * node.GetSolutionStepValue(KM.VECTOR_LAGRANGE_MULTIPLIER_X) for node in nodes]
        else: # Penalty without multipliers
            p = [- node.GetValue(CSMA.AUGMENTED_NORMAL_CONTACT_PRESSURE) if node.Is(KM.ACTIVE) else 0.0 for node in nodes]
            q = [- node.GetValue(CSMA.AUGMENTED_TANGENT_CONTACT_PRESSURE)[0] if node.Is(KM.ACTIVE) else 0.0 for node in nodes]
        return np.array(x), np.array(p), np.array(q)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        model_part = self.model["Structure"]
        process_info = model_part.ProcessInfo
        support = model_part.GetSubModelPart("Block_Support").Nodes
        Q = - sum(node.GetSolutionStepValue(KM.REACTION_X) for node in support)
        P = sum(node.GetSolutionStepValue(KM.REACTION_Y) for node in support)
        strategy = self._GetSolver()._GetSolutionStrategy()
        is_uzawa = hasattr(strategy, "GetNumberOfInnerIterations")
        x, p, q = self._GetTractions()
        self.history.append({
            "time" : process_info[KM.TIME], "converged" : bool(self.converged), "P" : P, "Q" : Q,
            "newton_iterations" : strategy.GetNumberOfInnerIterations() if is_uzawa else process_info[KM.NL_ITERATION_NUMBER],
            "x" : x.tolist(), "p" : p.tolist(), "q" : q.tolist()})

    def Finalize(self):
        super().Finalize()
        AddAnalyticalSolution(self.history)
        print(f"\n{'TIME':>6} {'CONV.':>6} {'NEWTON':>7} {'P':>9} {'Q/(mu*P)':>9} {'ERROR p':>9} {'ERROR q':>9}")
        for step in self.history:
            print(f"{step['time']:6.2f} {str(step['converged']):>6} {step['newton_iterations']:7d} {step['P']:9.2f} {step['Q'] / (FRICTION_COEFFICIENT * step['P']):9.4f} {step['error_p']:9.2%} {step['error_q']:9.2%}")
        with open(f"results_{self.name}.json", "w") as file:
            json.dump(self.history, file)

def AddAnalyticalSolution(history):
    """The analytical tractions of the resultants (P, Q) of each step. The errors are L2 norms, relative to p and to mu * p"""
    Q_reversal = None
    for previous, step, following in zip([None] + history[:-1], history, history[1:] + [None]):
        x = np.array(step["x"])
        P, Q = step["P"], step["Q"]
        a = analytical_solution.ContactHalfWidth(P, RADIUS, 70.0e3, 0.3)
        p = analytical_solution.NormalPressure(x, P, a)
        q = analytical_solution.TangentTraction(x, P, a, FRICTION_COEFFICIENT, Q, Q_reversal)
        weights = np.gradient(x)
        norm = lambda v: np.sqrt(np.sum(weights * v**2))
        step["a"] = a
        step["Q_reversal"] = Q_reversal
        step["error_p"] = norm(np.array(step["p"]) - p) / norm(p)
        step["error_q"] = norm(np.array(step["q"]) - q) / (FRICTION_COEFFICIENT * norm(p))
        if Q_reversal is None and previous and following and step["time"] > 1.05 and (Q - previous["Q"]) * (following["Q"] - Q) < 0.0:
            Q_reversal = Q

if __name__ == "__main__":
    with open(sys.argv[1] if len(sys.argv) > 1 else "ProjectParameters.json", "r") as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    CattaneoMindlinAnalysis(KM.Model(), parameters).Run()
