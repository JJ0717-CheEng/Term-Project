"""Simplified approach-to-equilibrium reactor model (not an elementary rate law)."""
import numpy as np
from models.reaction import calculate_equilibrium

R = 8.314462618  # J mol^-1 K^-1


def calculate_rate_constant(T, A_eff, Ea_eff):
    """Effective first-order rate constant, k=A_eff*exp(-Ea_eff/RT), in s^-1."""
    if not np.isfinite(T) or T <= 0:
        raise ValueError("Temperature must be a positive finite value in K.")
    if not np.isfinite(A_eff) or A_eff <= 0:
        raise ValueError("A_eff must be positive and finite (s^-1).")
    if not np.isfinite(Ea_eff) or Ea_eff < 0:
        raise ValueError("Ea_eff must be non-negative and finite (J/mol).")
    return float(A_eff * np.exp(-Ea_eff / (R*T)))


def calculate_outlet_extent(T, P, tau, A_eff, Ea_eff):
    """Outlet extent from xi_out=xi_eq*(1-exp(-k*tau)); tau in seconds."""
    if not np.isfinite(tau) or tau < 0:
        raise ValueError("Residence time must be non-negative and finite (s).")
    xi_eq = calculate_equilibrium(T, P)
    k = calculate_rate_constant(T, A_eff, Ea_eff)
    return float(xi_eq * (-np.expm1(-k*tau)))


def simulate_reactor(T, P, tau, A_eff, Ea_eff):
    xi_eq = calculate_equilibrium(T, P)
    k = calculate_rate_constant(T, A_eff, Ea_eff)
    xi_out = calculate_outlet_extent(T, P, tau, A_eff, Ea_eff)
    return {
        "temperature": float(T), "pressure": float(P),
        "residence_time": float(tau), "equilibrium_extent": xi_eq,
        "rate_constant": k, "outlet_extent": xi_out,
        "ammonia_produced": 2*xi_out,
        "nitrogen_conversion": xi_out*100.0,
    }


if __name__ == "__main__":
    result = simulate_reactor(700.0, 200.0, 60.0, 1e6, 100000.0)
    print("=== Simplified Haber-Bosch Kinetics Model ===")
    for key, value in result.items(): print(f"{key}: {value:.6g}")
