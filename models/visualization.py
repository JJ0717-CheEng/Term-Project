
"""Plots for operating-condition maps and the Pareto trade-off."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_pareto_front(results, pareto, output_path="pareto_front.png"):
    # Create a main plot and a zoomed-in Pareto region
    fig, (ax, zoom_ax) = plt.subplots(
        1, 2,
        figsize=(13, 6),
        gridspec_kw={"width_ratios": [2.1, 1.2]}
    )

    # Main plot: all operating conditions
    ax.scatter(
        results["specific_energy"],
        results["ammonia_produced"],
        label="All operating conditions",
        alpha=0.45
    )

    ax.scatter(
        pareto["specific_energy"],
        pareto["ammonia_produced"],
        label="Pareto-optimal solutions",
        marker="*",
        s=180
    )

    ordered = pareto.sort_values("specific_energy")

    if len(ordered) > 1:
        ax.plot(
            ordered["specific_energy"],
            ordered["ammonia_produced"],
            linestyle="--",
            label="Pareto front"
        )

    ax.set_xlabel("Specific energy (kJ/mol NH3)")
    ax.set_ylabel("Ammonia produced (mol per feed basis)")
    ax.set_title("Overall Production-Energy Trade-off")
    ax.grid(True, alpha=0.3)
    ax.legend()

    # Zoomed plot: focus on the Pareto-optimal region
    zoom_ax.scatter(
        results["specific_energy"],
        results["ammonia_produced"],
        alpha=0.35,
        s=12,
        label="Operating conditions"
    )

    zoom_ax.scatter(
        pareto["specific_energy"],
        pareto["ammonia_produced"],
        marker="*",
        s=220,
        edgecolors="black",
        linewidths=0.5,
        label="Pareto solutions"
    )

    if len(ordered) > 1:
        zoom_ax.plot(
            ordered["specific_energy"],
            ordered["ammonia_produced"],
            linestyle="--",
            linewidth=1.5,
            label="Pareto front"
        )

    # Set zoom limits based on Pareto data
    x_min = pareto["specific_energy"].min()
    x_max = pareto["specific_energy"].max()
    y_min = pareto["ammonia_produced"].min()
    y_max = pareto["ammonia_produced"].max()

    x_padding = max((x_max - x_min) * 0.2, 0.01)
    y_padding = max((y_max - y_min) * 0.2, 0.0001)

    zoom_ax.set_xlim(x_min - x_padding, x_max + x_padding)
    zoom_ax.set_ylim(y_min - y_padding, y_max + y_padding)

    zoom_ax.set_xlabel("Specific energy (kJ/mol NH3)")
    zoom_ax.set_ylabel("Ammonia produced")
    zoom_ax.set_title("Zoomed Pareto Region")
    zoom_ax.grid(True, alpha=0.3)
    zoom_ax.legend(fontsize=8)

    fig.suptitle("Haber-Bosch: Production-Energy Trade-off")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def plot_operating_map(results, output_path="operating_map.png"):
    pivot = results.pivot(
        index="temperature",
        columns="pressure",
        values="ammonia_produced"
    )

    fig, ax = plt.subplots(figsize=(9, 6))
    contour = ax.contourf(
        pivot.columns,
        pivot.index,
        pivot.values,
        levels=20
    )

    fig.colorbar(
        contour,
        ax=ax,
        label="Ammonia produced (mol per feed basis)"
    )

    ax.set_xlabel("Pressure (bar)")
    ax.set_ylabel("Temperature (K)")
    ax.set_title("Ammonia Production Operating Map")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)
