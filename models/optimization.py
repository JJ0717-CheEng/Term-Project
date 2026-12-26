"""Grid-search multi-objective optimization and Pareto filtering."""
import numpy as np
import pandas as pd
from models.kinetics import simulate_reactor
from models.energy import calculate_specific_energy


def evaluate_condition(T, P, tau, A_eff, Ea_eff):
    reactor = simulate_reactor(T, P, tau, A_eff, Ea_eff)
    energy = calculate_specific_energy(T, P, tau, A_eff, Ea_eff)
    return {
        "temperature": float(T), "pressure": float(P),
        "ammonia_produced": reactor["ammonia_produced"],
        "nitrogen_conversion": reactor["nitrogen_conversion"],
        "specific_energy": energy["specific_energy"],
    }


def generate_results(T_range, P_range, tau, A_eff, Ea_eff):
    T_values, P_values = np.asarray(T_range, dtype=float), np.asarray(P_range, dtype=float)
    if T_values.ndim != 1 or P_values.ndim != 1 or not len(T_values) or not len(P_values):
        raise ValueError("Temperature and pressure ranges must be non-empty 1D sequences.")
    if not np.all(np.isfinite(T_values)) or np.any(T_values <= 0):
        raise ValueError("All temperatures must be positive and finite (K).")
    if not np.all(np.isfinite(P_values)) or np.any(P_values < 1.0):
        raise ValueError("All pressures must be finite and >= 1 bar for this energy model.")
    rows = [evaluate_condition(T, P, tau, A_eff, Ea_eff) for T in T_values for P in P_values]
    return pd.DataFrame(rows)


def find_pareto_front(df):
    """Maximize ammonia produced and minimize specific energy; retain non-dominated rows."""
    required = {"ammonia_produced", "specific_energy"}
    if not required.issubset(df.columns):
        raise ValueError(f"Input DataFrame must contain columns: {sorted(required)}")
    if df.empty:
        return df.copy()
    values = df[["ammonia_produced", "specific_energy"]].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError("Objective values must all be finite.")
    production, energy = values[:, 0], values[:, 1]
    mask = np.ones(len(df), dtype=bool)
    for i in range(len(df)):
        dominates_i = ((production >= production[i]) & (energy <= energy[i]) &
                       ((production > production[i]) | (energy < energy[i])))
        if np.any(dominates_i): mask[i] = False
    return df.loc[mask].copy().sort_values(["specific_energy", "ammonia_produced"]).reset_index(drop=True)
