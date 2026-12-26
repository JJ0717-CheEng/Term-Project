"""Plots for operating-condition maps and the Pareto trade-off."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_pareto_front(results, pareto, output_path="pareto_front.png"):
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(results["specific_energy"], results["ammonia_produced"],
               label="All operating conditions", alpha=0.45)
    ax.scatter(pareto["specific_energy"], pareto["ammonia_produced"],
               label="Pareto-optimal solutions", marker="*", s=180)
    ordered = pareto.sort_values("specific_energy")
    if len(ordered) > 1:
        ax.plot(ordered["specific_energy"], ordered["ammonia_produced"],
                linestyle="--", label="Pareto front")
    ax.set_xlabel("Specific energy (kJ/mol NH3)")
    ax.set_ylabel("Ammonia produced (mol per feed basis)")
    ax.set_title("Haber-Bosch: Production-Energy Trade-off")
    ax.grid(True, alpha=0.3); ax.legend(); fig.tight_layout()
    fig.savefig(output_path, dpi=300); plt.close(fig)


def plot_operating_map(results, output_path="operating_map.png"):
    pivot = results.pivot(index="temperature", columns="pressure", values="ammonia_produced")
    fig, ax = plt.subplots(figsize=(9, 6))
    contour = ax.contourf(pivot.columns, pivot.index, pivot.values, levels=20)
    fig.colorbar(contour, ax=ax, label="Ammonia produced (mol per feed basis)")
    ax.set_xlabel("Pressure (bar)"); ax.set_ylabel("Temperature (K)")
    ax.set_title("Ammonia Production Operating Map")
    fig.tight_layout(); fig.savefig(output_path, dpi=300); plt.close(fig)
