"""First-pass energy estimate: ideal isothermal compression + sensible feed heating."""
import numpy as np
from models.kinetics import simulate_reactor

R = 8.314462618  # J mol^-1 K^-1
T_IN = 298.15    # K
P_IN = 1.0       # bar
N_N2, N_H2 = 1.0, 3.0  # mol, feed basis
CP_N2, CP_H2 = 29.1, 28.8  # J mol^-1 K^-1, constant approximations


def calculate_compression_work(P):
    """Ideal isothermal reversible compression work for the complete feed (J)."""
    if not np.isfinite(P) or P < P_IN:
        raise ValueError("Operating pressure must be finite and >= inlet pressure (1 bar).")
    return float((N_N2+N_H2)*R*T_IN*np.log(P/P_IN))


def calculate_heating_duty(T):
    """Sensible heat to raise the feed from T_IN to T, without heat recovery (J)."""
    if not np.isfinite(T) or T < T_IN:
        raise ValueError("Reactor temperature must be finite and >= inlet temperature.")
    return float((N_N2*CP_N2 + N_H2*CP_H2)*(T-T_IN))


def calculate_specific_energy(T, P, tau, A_eff, Ea_eff):
    """Return energy terms and kJ per mol NH3 produced on the stated feed basis."""
    reactor = simulate_reactor(T, P, tau, A_eff, Ea_eff)
    ammonia = reactor["ammonia_produced"]
    if ammonia <= 0:
        raise ValueError("Ammonia production is zero; specific energy is undefined.")
    work = calculate_compression_work(P)
    heat = calculate_heating_duty(T)
    total = work + heat
    return {
        "compression_work": work, "heating_duty": heat,
        "total_energy": total, "ammonia_produced": ammonia,
        "specific_energy": total/ammonia/1000.0,
    }


if __name__ == "__main__":
    result = calculate_specific_energy(700.0, 200.0, 60.0, 1e6, 100000.0)
    print("=== Simplified Energy Model ===")
    for key, value in result.items(): print(f"{key}: {value:.4f}")
