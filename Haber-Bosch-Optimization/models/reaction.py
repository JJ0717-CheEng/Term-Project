
import numpy as np
from scipy.optimize import brentq

# ==========================================
# 1. Thermodynamic Parameters
# ==========================================

R = 8.314462618          # Gas constant (J/mol/K)
P_STANDARD = 1.0         # Standard pressure (bar)

# Approximate standard reaction properties at 298.15 K
DELTA_H = -91880         # Reaction enthalpy (J/mol reaction)
DELTA_S = -198.11        # Reaction entropy (J/mol/K)

T_REF = 298.15


# ==========================================
# 2. Equilibrium Constant
# ==========================================

def calculate_kp(T):
    """
    Calculate equilibrium constant using
    the van't Hoff equation.

    Parameters:
        T: Temperature (K)

    Returns:
        Kp: Dimensionless equilibrium constant
    """

    if T <= 0:
        raise ValueError("Temperature must be positive.")

    ln_kp = (
        DELTA_S / R
        - DELTA_H / (R * T)
    )

    return np.exp(ln_kp)


# ==========================================
# 3. Reaction Quotient
# ==========================================

def calculate_log_q(xi, P):
    """
    Calculate the logarithm of reaction quotient.

    Initial feed:
        N2 = 1 mol
        H2 = 3 mol
        NH3 = 0 mol
    """

    if not 0 < xi < 1:
        raise ValueError("Reaction extent must be between 0 and 1.")

    if P <= 0:
        raise ValueError("Pressure must be positive.")

    n_n2 = 1 - xi
    n_h2 = 3 - 3 * xi
    n_nh3 = 2 * xi

    n_total = n_n2 + n_h2 + n_nh3

    y_n2 = n_n2 / n_total
    y_h2 = n_h2 / n_total
    y_nh3 = n_nh3 / n_total

    # Dimensionless partial pressures
    p_n2 = y_n2 * P / P_STANDARD
    p_h2 = y_h2 * P / P_STANDARD
    p_nh3 = y_nh3 * P / P_STANDARD

    log_q = (
        2 * np.log(p_nh3)
        - np.log(p_n2)
        - 3 * np.log(p_h2)
    )

    return log_q


# ==========================================
# 4. Solve Chemical Equilibrium
# ==========================================

def calculate_equilibrium(T, P):
    """
    Calculate equilibrium reaction extent.

    Parameters:
        T: Temperature (K)
        P: Total pressure (bar)

    Returns:
        xi_eq: Equilibrium reaction extent
    """

    kp = calculate_kp(T)
    log_kp = np.log(kp)

    def equilibrium_equation(xi):
        return calculate_log_q(xi, P) - log_kp

    xi_eq = brentq(
        equilibrium_equation,
        1e-12,
        1 - 1e-12
    )

    return xi_eq


# ==========================================
# 5. Test the Model
# ==========================================

if __name__ == "__main__":

    T = 700       # K
    P = 200       # bar

    kp = calculate_kp(T)
    xi = calculate_equilibrium(T, P)

    print("=== Haber-Bosch Equilibrium Model ===")
    print(f"Temperature: {T} K")
    print(f"Pressure: {P} bar")
    print(f"Equilibrium constant Kp: {kp:.6e}")
    print(f"Equilibrium extent: {xi:.6f}")
    print(f"Nitrogen conversion: {xi * 100:.2f}%")
    print(f"Ammonia produced: {2 * xi:.6f} mol")
