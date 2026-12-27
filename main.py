"""Interactive Haber-Bosch model and multi-objective grid search."""
from pathlib import Path
import numpy as np
from models.optimization import generate_results, find_pareto_front
from models.visualization import plot_pareto_front, plot_operating_map

ROOT = Path(__file__).resolve().parent
RESULTS_DIR = ROOT / "results" / "latest"

# Default settings reproduce the current refined search (16,441 conditions).
DEFAULT_T_MIN = 600.0       # K
DEFAULT_T_MAX = 800.0       # K
DEFAULT_T_STEP = 0.5        # K
DEFAULT_P_MIN = 100.0       # bar
DEFAULT_P_MAX = 300.0       # bar
DEFAULT_P_STEP = 5.0        # bar
DEFAULT_TAU = 60.0          # s

# Illustrative effective kinetic parameters; kept fixed to preserve the model.
A_EFF = 1.0e6               # s^-1
EA_EFF = 100000.0           # J/mol


def build_range(minimum, maximum, step, name, lower_limit):
    """Build an inclusive, evenly spaced grid and validate its inputs."""
    values = (minimum, maximum, step)
    if not all(np.isfinite(value) for value in values):
        raise ValueError(f"{name} values must be finite numbers.")
    if minimum < lower_limit:
        raise ValueError(f"Minimum {name} must be >= {lower_limit}.")
    if maximum < minimum:
        raise ValueError(f"Maximum {name} must be >= minimum {name}.")
    if step <= 0:
        raise ValueError(f"{name} step must be greater than zero.")

    intervals = (maximum - minimum) / step
    rounded_intervals = round(intervals)
    if not np.isclose(intervals, rounded_intervals, rtol=1e-9, atol=1e-9):
        raise ValueError(
            f"The {name} range must be divisible by its step. "
            f"({maximum} - {minimum}) / {step} must be an integer."
        )
    return np.linspace(minimum, maximum, rounded_intervals + 1)


def ask_float(prompt, default, minimum=None):
    """Read a numeric value; pressing Enter accepts the displayed default."""
    while True:
        raw = input(f"{prompt} [{default}]: ").strip()
        if not raw:
            return float(default)
        try:
            value = float(raw)
            if not np.isfinite(value):
                raise ValueError
            if minimum is not None and value < minimum:
                print(f"Please enter a value >= {minimum}.")
                continue
            return value
        except ValueError:
            print("Invalid input. Please enter a valid number.")


def get_user_settings():
    """Collect temperature, pressure and residence-time settings."""
    print("\nEnter operating-condition search settings.")
    print("Press Enter to use the default value shown in [brackets].\n")

    while True:
        t_min = ask_float("Minimum temperature (K)", DEFAULT_T_MIN, 1.0)
        t_max = ask_float("Maximum temperature (K)", DEFAULT_T_MAX, 1.0)
        t_step = ask_float("Temperature step (K)", DEFAULT_T_STEP, 0.0)
        try:
            t_range = build_range(t_min, t_max, t_step, "temperature", 1.0)
            break
        except ValueError as error:
            print(f"Temperature settings error: {error}")
            print("Please enter the temperature settings again.\n")

    while True:
        p_min = ask_float("Minimum pressure (bar)", DEFAULT_P_MIN, 1.0)
        p_max = ask_float("Maximum pressure (bar)", DEFAULT_P_MAX, 1.0)
        p_step = ask_float("Pressure step (bar)", DEFAULT_P_STEP, 0.0)
        try:
            p_range = build_range(p_min, p_max, p_step, "pressure", 1.0)
            break
        except ValueError as error:
            print(f"Pressure settings error: {error}")
            print("Please enter the pressure settings again.\n")

    tau = ask_float("Residence time (s)", DEFAULT_TAU, 0.0)
    if tau <= 0:
        while tau <= 0:
            print("Residence time must be greater than zero.")
            tau = ask_float("Residence time (s)", DEFAULT_TAU, 0.0)

    return t_range, p_range, tau


def run_optimization(T_RANGE=None, P_RANGE=None, tau=DEFAULT_TAU):
    """Run the model, save CSV results, and generate both figures."""
    if T_RANGE is None:
        T_RANGE = build_range(
            DEFAULT_T_MIN, DEFAULT_T_MAX, DEFAULT_T_STEP, "temperature", 1.0
        )
    if P_RANGE is None:
        P_RANGE = build_range(
            DEFAULT_P_MIN, DEFAULT_P_MAX, DEFAULT_P_STEP, "pressure", 1.0
        )

    print("\n" + "=" * 58)
    print("Haber-Bosch Multi-objective Optimization")
    print("=" * 58)
    print("Model: ideal-gas equilibrium + simplified approach-to-equilibrium kinetics")
    print("Energy: ideal isothermal compression + sensible feed heating")
    print(f"Temperature: {np.min(T_RANGE):.2f}-{np.max(T_RANGE):.2f} K "
          f"({len(T_RANGE)} points)")
    print(f"Pressure: {np.min(P_RANGE):.2f}-{np.max(P_RANGE):.2f} bar "
          f"({len(P_RANGE)} points)")
    print(f"Residence time: {tau:.2f} s")
    print("Note: kinetic parameters are illustrative, not experimentally validated.")

    results = generate_results(T_RANGE, P_RANGE, tau, A_EFF, EA_EFF)
    pareto = find_pareto_front(results)

    # Keep generated files in a dedicated folder; current results are replaced each run.
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    results.to_csv(RESULTS_DIR / "optimization_results.csv", index=False)
    pareto.to_csv(RESULTS_DIR / "pareto_results.csv", index=False)
    plot_pareto_front(results, pareto, RESULTS_DIR / "pareto_front.png")
    plot_operating_map(results, RESULTS_DIR / "operating_map.png")

    print("\nOptimization results")
    print(f"Total operating conditions: {len(results)}")
    print(f"Pareto-optimal solutions: {len(pareto)}")
    if not pareto.empty:
        print(pareto.to_string(index=False))
    print("\nSaved results to results/latest/:")
    print("  optimization_results.csv, pareto_results.csv,")
    print("  pareto_front.png, operating_map.png")

    if not pareto.empty and np.isclose(pareto["pressure"].max(), np.max(P_RANGE)):
        print("\nBoundary warning: at least one Pareto solution is at the maximum tested pressure.")
        print("This is a search-bound result, not proof of a real industrial optimum.")
    print("\nCompleted successfully.")
    return results, pareto


def main():
    T_RANGE, P_RANGE, tau = get_user_settings()
    run_optimization(T_RANGE, P_RANGE, tau)


if __name__ == "__main__":
    main()