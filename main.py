"""Run the complete Haber-Bosch model and multi-objective grid search."""
from pathlib import Path
import numpy as np
from models.optimization import generate_results, find_pareto_front
from models.visualization import plot_pareto_front, plot_operating_map

ROOT = Path(__file__).resolve().parent
T_RANGE = np.arange(600.0, 800.0 + 0.25, 0.5)  # K
P_RANGE = np.linspace(100.0, 300.0, 41)  # bar
TAU = 60.0                               # s
A_EFF = 1.0e6                            # s^-1, illustrative effective parameter
EA_EFF = 100000.0                        # J/mol, illustrative effective parameter


def run_optimization():
    print("="*58)
    print("Haber-Bosch Multi-objective Optimization")
    print("="*58)
    print("Model: ideal-gas equilibrium + simplified approach-to-equilibrium kinetics")
    print("Energy: ideal isothermal compression + sensible feed heating")
    print(f"Temperature: {T_RANGE.min():.1f}-{T_RANGE.max():.1f} K")
    print(f"Pressure: {P_RANGE.min():.1f}-{P_RANGE.max():.1f} bar")
    print(f"Residence time: {TAU:.1f} s")
    print("Note: kinetic parameters are illustrative, not experimentally validated.")

    results = generate_results(T_RANGE, P_RANGE, TAU, A_EFF, EA_EFF)
    pareto = find_pareto_front(results)
    results.to_csv(ROOT/"optimization_results.csv", index=False)
    pareto.to_csv(ROOT/"pareto_results.csv", index=False)
    plot_pareto_front(results, pareto, ROOT/"pareto_front.png")
    plot_operating_map(results, ROOT/"operating_map.png")

    print("\nOptimization results")
    print(f"Total operating conditions: {len(results)}")
    print(f"Pareto-optimal solutions: {len(pareto)}")
    print(pareto.to_string(index=False))
    print("\nSaved: optimization_results.csv, pareto_results.csv,")
    print("       pareto_front.png, operating_map.png")
    if not pareto.empty and np.isclose(pareto["pressure"].max(), P_RANGE.max()):
        print("\nBoundary warning: at least one Pareto solution is at the maximum tested pressure.")
        print("This is a search-bound result, not proof of a real industrial optimum.")
    print("\nCompleted successfully.")
    return results, pareto


if __name__ == "__main__":
    run_optimization()
