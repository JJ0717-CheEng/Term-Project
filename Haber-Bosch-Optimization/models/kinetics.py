
import numpy as np
from models.reaction import calculate_equilibrium


# ==========================================
# 1. Physical Constants
# ==========================================

R = 8.314462618  # J/(mol K)


# ==========================================
# 2. Arrhenius Equation
# ==========================================

def calculate_rate_constant(T, A_eff, Ea_eff):
    """
    Calculate effective rate constant
    using the Arrhenius equation.

    Parameters:
        T: Temperature (K)
        A_eff: Effective pre-exponential factor (1/s)
        Ea_eff: Effective activation energy (J/mol)

    Returns:
        k: Effective rate constant (1/s)
    """

    if T <= 0:
        raise ValueError("Temperature must be positive.")

    if A_eff <= 0 or Ea_eff < 0:
        raise ValueError("Invalid kinetic parameters.")

    k = A_eff * np.exp(-Ea_eff / (R * T))

    return k


# ==========================================
# 3. Reactor Model
# ==========================================

def calculate_outlet_extent(
    T, P, tau, A_eff, Ea_eff
):
    """
    Calculate outlet reaction extent
    using the first-order approach-to-equilibrium model.

    Parameters:
        T: Temperature (K)
        P: Pressure (bar)
        tau: Residence time (s)
        A_eff: Effective pre-exponential factor (1/s)
        Ea_eff: Effective activation energy (J/mol)

    Returns:
        xi_out: Outlet reaction extent
    """

    if tau < 0:
        raise ValueError("Residence time cannot be negative.")

    # Calculate equilibrium extent
    xi_eq = calculate_equilibrium(T, P)

    # Calculate rate constant
    k = calculate_rate_constant(T, A_eff, Ea_eff)

    # Calculate outlet reaction extent
    xi_out = xi_eq * (1 - np.exp(-k * tau))

    return xi_out


# ==========================================
# 4. Reactor Simulation
# ==========================================

def simulate_reactor(
    T, P, tau, A_eff, Ea_eff
):
    """
    Simulate a simplified Haber-Bosch reactor.

    Returns:
        Dictionary containing simulation results.
    """

    xi_eq = calculate_equilibrium(T, P)

    k = calculate_rate_constant(
        T, A_eff, Ea_eff
    )

    xi_out = calculate_outlet_extent(
        T, P, tau, A_eff, Ea_eff
    )

    ammonia_produced = 2 * xi_out

    nitrogen_conversion = xi_out * 100

    return {
        "temperature": T,
        "pressure": P,
        "residence_time": tau,
        "equilibrium_extent": xi_eq,
        "rate_constant": k,
        "outlet_extent": xi_out,
        "ammonia_produced": ammonia_produced,
        "nitrogen_conversion": nitrogen_conversion
    }


# ==========================================
# 5. Test the Model
# ==========================================

if __name__ == "__main__":

    T = 700          # K
    P = 200          # bar
    tau = 60         # s

    # Illustrative parameters for software testing only.
    # These are NOT experimentally validated parameters.
    A_eff = 1e6      # 1/s
    Ea_eff = 100000  # J/mol

    result = simulate_reactor(
        T, P, tau, A_eff, Ea_eff
    )

    print("=== Haber-Bosch Kinetics Model ===")

    for key, value in result.items():
        print(f"{key}: {value:.6f}")
