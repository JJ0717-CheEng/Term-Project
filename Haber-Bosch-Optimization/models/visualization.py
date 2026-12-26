
import pandas as pd
import matplotlib.pyplot as plt


# ==========================================
# 1. Load Optimization Results
# ==========================================

def load_results(filename="optimization_results.csv"):
    return pd.read_csv(filename)


def load_pareto(filename="pareto_results.csv"):
    return pd.read_csv(filename)


# ==========================================
# 2. Plot Pareto Front
# ==========================================

def plot_pareto_front(results, pareto):

    plt.figure(figsize=(8, 6))

    plt.scatter(
        results["specific_energy"],
        results["ammonia_produced"],
        label="All operating conditions",
        alpha=0.5
    )

    plt.scatter(
        pareto["specific_energy"],
        pareto["ammonia_produced"],
        label="Pareto optimal solutions",
        marker="*",
        s=180
    )

    pareto_sorted = pareto.sort_values("specific_energy")

    plt.plot(
        pareto_sorted["specific_energy"],
        pareto_sorted["ammonia_produced"],
        linestyle="--",
        label="Pareto front"
    )

    plt.xlabel("Specific Energy (kJ/mol NH3)")
    plt.ylabel("Ammonia Produced (mol)")
    plt.title("Pareto Front of Haber-Bosch Process")

    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    plt.savefig("pareto_front.png", dpi=300)
    plt.show()


# ==========================================
# 3. Plot Operating Map
# ==========================================

def plot_operating_map(results):

    pivot_table = results.pivot(
        index="temperature",
        columns="pressure",
        values="ammonia_produced"
    )

    plt.figure(figsize=(9, 6))

    contour = plt.contourf(
        pivot_table.columns,
        pivot_table.index,
        pivot_table.values,
        levels=20
    )

    plt.colorbar(
        contour,
        label="Ammonia Produced (mol)"
    )

    plt.xlabel("Pressure (bar)")
    plt.ylabel("Temperature (K)")
    plt.title("Ammonia Production Operating Map")

    plt.tight_layout()

    plt.savefig("operating_map.png", dpi=300)
    plt.show()


# ==========================================
# 4. Main
# ==========================================

if __name__ == "__main__":

    results = load_results()
    pareto = load_pareto()

    plot_pareto_front(results, pareto)
    plot_operating_map(results)

    print("Visualization completed.")
