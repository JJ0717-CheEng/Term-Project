
import numpy as np
import pandas as pd

from models.kinetics import simulate_reactor
from models.energy import calculate_specific_energy


# ==========================================
# 1. Evaluate One Operating Condition
# ==========================================

def evaluate_condition(T, P, tau, A_eff, Ea_eff):

    reactor = simulate_reactor(T, P, tau, A_eff, Ea_eff)

    energy = calculate_specific_energy(
        T, P, tau, A_eff, Ea_eff
    )

    return {
        "temperature": T,
        "pressure": P,
        "ammonia_produced": reactor["ammonia_produced"],
        "nitrogen_conversion": reactor["nitrogen_conversion"],
        "specific_energy": energy["specific_energy"]
    }


# ==========================================
# 2. Generate Operating Conditions
# ==========================================

def generate_results(
    T_range,
    P_range,
    tau,
    A_eff,
    Ea_eff
):

    results = []

    for T in T_range:
        for P in P_range:

            result = evaluate_condition(
                T, P, tau, A_eff, Ea_eff
            )

            results.append(result)

    return pd.DataFrame(results)


# ==========================================
# 3. Pareto Optimization
# ==========================================

def find_pareto_front(df):

    ammonia = df["ammonia_produced"].to_numpy()
    energy = df["specific_energy"].to_numpy()

    pareto_mask = np.ones(len(df), dtype=bool)

    for i in range(len(df)):

        dominated = (
            (ammonia >= ammonia[i]) &
            (energy <= energy[i]) &
            (
                (ammonia > ammonia[i]) |
                (energy < energy[i])
            )
        )

        if np.any(dominated):
            pareto_mask[i] = False

    pareto_df = df.loc[pareto_mask].copy()

    return pareto_df.sort_values("ammonia_produced")


# ==========================================
# 4. Main Test
# ==========================================

if __name__ == "__main__":

    T_range = np.linspace(600, 800, 21)
    P_range = np.linspace(100, 300, 21)

    tau = 60

    # Illustrative parameters for software testing only
    A_eff = 1e6
    Ea_eff = 100000

    results = generate_results(
        T_range,
        P_range,
        tau,
        A_eff,
        Ea_eff
    )

    pareto = find_pareto_front(results)

    print("=== Multi-objective Optimization ===")

    print(f"Total conditions: {len(results)}")
    print(f"Pareto solutions: {len(pareto)}")

    print("\n=== Pareto Optimal Solutions ===")

    print(pareto.to_string(index=False))

    results.to_csv(
        "optimization_results.csv",
        index=False
    )

    pareto.to_csv(
        "pareto_results.csv",
        index=False
    )

    print("\nResults saved successfully.")
