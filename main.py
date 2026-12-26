
import numpy as np
from pathlib import Path

from models.optimization import generate_results, find_pareto_front
from models.visualization import plot_pareto_front, plot_operating_map


# ==========================================
# 1. Project Settings
# ==========================================

PROJECT_DIR = Path(__file__).resolve().parent

# Operating conditions
T_RANGE = np.linspace(600, 800, 21)  # K
P_RANGE = np.linspace(100, 300, 21)  # bar

# Reactor parameters
TAU = 60          # Residence time (s)
A_EFF = 1e6       # Effective pre-exponential factor (1/s)
EA_EFF = 100000   # Effective activation energy (J/mol)


# ==========================================
# 2. Run Optimization
# ==========================================

def run_optimization():

    print("=" * 50)
    print("Haber-Bosch Multi-objective Optimization")
    print("=" * 50)

    print("\n[1] Operating Conditions")
    print(f"Temperature: {T_RANGE[0]:.1f} - {T_RANGE[-1]:.1f} K")
    print(f"Pressure: {P_RANGE[0]:.1f} - {P_RANGE[-1]:.1f} bar")
    print(f"Residence time: {TAU} s")

    print("\n[2] Running Optimization...")

    results = generate_results(
        T_RANGE,
        P_RANGE,
        TAU,
        A_EFF,
        EA_EFF
    )

    pareto = find_pareto_front(results)

    print("\n[3] Optimization Results")
    print(f"Total operating conditions: {len(results)}")
    print(f"Pareto optimal solutions: {len(pareto)}")

    print("\nPareto Optimal Solutions:")
    print(pareto.to_string(index=False))

    # Save results
    results.to_csv(
        PROJECT_DIR / "optimization_results.csv",
        index=False
    )

    pareto.to_csv(
        PROJECT_DIR / "pareto_results.csv",
        index=False
    )

    print("\n[4] Generating Figures...")

    # Generate visualizations
    plot_pareto_front(results, pareto)
    plot_operating_map(results)

    print("\n[5] Files Saved")
    print(" - optimization_results.csv")
    print(" - pareto_results.csv")
    print(" - pareto_front.png")
    print(" - operating_map.png")

    print("\nOptimization completed successfully!")


# ==========================================
# 3. Main Program
# ==========================================

if __name__ == "__main__":

    run_optimization()
