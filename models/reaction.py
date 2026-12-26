"""Thermodynamic equilibrium model for the Haber-Bosch reaction.

Reaction basis: N2 + 3 H2 <-> 2 NH3
Feed basis: 1 mol N2 + 3 mol H2, initially no NH3.
Ideal-gas fugacity approximation and constant reaction heat-capacity change.
"""
import numpy as np
from scipy.optimize import brentq

R = 8.314462618              # J mol^-1 K^-1
P_STANDARD = 1.0             # bar
T_REF = 298.15                # K
DELTA_H_REF = -91_880.0       # J mol^-1 reaction, at T_REF
DELTA_S_REF = -198.11         # J mol^-1 K^-1 reaction, at T_REF
# Approximate standard molar heat capacities near room temperature (J mol^-1 K^-1)
CP_N2 = 29.1
CP_H2 = 28.8
CP_NH3 = 35.1
DELTA_CP = 2 * CP_NH3 - CP_N2 - 3 * CP_H2


def calculate_reaction_properties(T):
    """Return approximate reaction enthalpy and entropy at T (J/mol, J/mol/K).

    Kirchhoff corrections use a constant Delta Cp approximation.
    """
    if not np.isfinite(T) or T <= 0:
        raise ValueError("Temperature must be a positive finite value in K.")
    delta_h = DELTA_H_REF + DELTA_CP * (T - T_REF)
    delta_s = DELTA_S_REF + DELTA_CP * np.log(T / T_REF)
    return delta_h, delta_s


def calculate_kp(T):
    """Dimensionless equilibrium constant using corrected van't Hoff relation."""
    delta_h, delta_s = calculate_reaction_properties(T)
    ln_kp = delta_s / R - delta_h / (R * T)
    # Avoid silent numerical overflow/underflow outside a meaningful range.
    if ln_kp > 700 or ln_kp < -700:
        raise ValueError("Temperature gives an out-of-range equilibrium constant.")
    return float(np.exp(ln_kp))


def calculate_log_q(xi, P):
    """Log reaction quotient for ideal gases at reaction extent xi.

    Partial pressures are divided by the 1 bar standard pressure, so Qp is
    dimensionless. The admissible extent is 0 < xi < 1 mol reaction.
    """
    if not np.isfinite(xi) or not 0 < xi < 1:
        raise ValueError("Reaction extent must satisfy 0 < xi < 1.")
    if not np.isfinite(P) or P <= 0:
        raise ValueError("Pressure must be a positive finite value in bar.")
    n_n2, n_h2, n_nh3 = 1 - xi, 3 - 3 * xi, 2 * xi
    n_total = n_n2 + n_h2 + n_nh3
    y_n2, y_h2, y_nh3 = n_n2/n_total, n_h2/n_total, n_nh3/n_total
    p_n2 = y_n2 * P / P_STANDARD
    p_h2 = y_h2 * P / P_STANDARD
    p_nh3 = y_nh3 * P / P_STANDARD
    return float(2*np.log(p_nh3) - np.log(p_n2) - 3*np.log(p_h2))


def calculate_equilibrium(T, P):
    """Solve Qp=Kp for equilibrium reaction extent (mol reaction per feed basis)."""
    if not np.isfinite(P) or P <= 0:
        raise ValueError("Pressure must be a positive finite value in bar.")
    log_kp = np.log(calculate_kp(T))
    def residual(xi):
        return calculate_log_q(xi, P) - log_kp
    return float(brentq(residual, 1e-12, 1 - 1e-12))


if __name__ == "__main__":
    T, P = 700.0, 200.0
    xi = calculate_equilibrium(T, P)
    print("=== Haber-Bosch Equilibrium Model ===")
    print(f"Temperature: {T:.1f} K | Pressure: {P:.1f} bar")
    print(f"Delta Cp: {DELTA_CP:.2f} J/(mol reaction K)")
    print(f"Kp: {calculate_kp(T):.6e}")
    print(f"Equilibrium N2 conversion: {xi*100:.2f}%")
    print(f"Equilibrium NH3: {2*xi:.6f} mol per stated feed basis")
