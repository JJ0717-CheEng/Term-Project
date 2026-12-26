
import numpy as np
from models.kinetics import simulate_reactor

# ==========================================
# 1. Physical Constants
# ==========================================

R = 8.314462618  # J/(mol K)

# Feed conditions
T_IN = 298.15    # K
P_IN = 1.0       # bar

# Feed composition (mol)
N_N2 = 1.0
N_H2 = 3.0
N_TOTAL = N_N2 + N_H2

# Molar heat capacities (J/(mol K))
CP_N2 = 29.1
CP_H2 = 28.8


# ==========================================
# 2. Compression Work
# ==========================================

def calculate_compression_work(P):
    """
    Calculate ideal isothermal reversible compression work.

    Parameters:
        P: Operating pressure (bar)

    Returns:
        Compression work (J)
    """

    if P < P_IN:
        raise ValueError("Operating pressure cannot be below inlet pressure.")

    work = N_TOTAL * R * T_IN * np.log(P / P_IN)

    return work


# ==========================================
# 3. Feed Heating Duty
# ==========================================

def calculate_heating_duty(T):
    """
    Calculate the sensible heat required to heat the feed.

    Parameters:
        T: Reactor operating temperature (K)

    Returns:
        Heating duty (J)
    """

    if T < T_IN:
        raise ValueError("Reactor temperature cannot be below inlet temperature.")

    q_n2 = N_N2 * CP_N2 * (T - T_IN)
    q_h2 = N_H2 * CP_H2 * (T - T_IN)

    return q_n2 + q_h2


# ==========================================
# 4. Specific Energy Consumption
# ==========================================

def calculate_specific_energy(T, P, tau, A_eff, Ea_eff):
    """
    Calculate energy consumption per mole of ammonia.

    Returns:
        Dictionary containing energy results.
    """

    reactor = simulate_reactor(T, P, tau, A_eff, Ea_eff)

    xi_out = reactor["outlet_extent"]
    ammonia_produced = 2 * xi_out

    if ammonia_produced <= 0:
        raise ValueError("Ammonia production must be positive.")

    work = calculate_compression_work(P)
    heat = calculate_heating_duty(T)

    total_energy = work + heat

    specific_energy = total_energy / ammonia_produced

    return {
        "compression_work": work,
        "heating_duty": heat,
        "total_energy": total_energy,
        "ammonia_produced": ammonia_produced,
        "specific_energy": specific_energy / 1000
    }


# ==========================================
# 5. Test
# ==========================================

if __name__ == "__main__":

    T = 700
    P = 200
    tau = 60

    # Illustrative parameters for software testing only
    A_eff = 1e6
    Ea_eff = 100000

    result = calculate_specific_energy(
        T, P, tau, A_eff, Ea_eff
    )

    print("=== Haber-Bosch Energy Model ===")

    for key, value in result.items():
        print(f"{key}: {value:.4f}")
