"""Figures for a qPCR run: amplification curves, melt curves, Ct summaries.

All functions take a matplotlib Axes so figures can be composed, and return
the Axes. Styling is deliberately plain so the figures drop into a report or
a slide without looking like a screenshot of instrument software.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# A colourblind-safe qualitative palette (Okabe-Ito).
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#F0E442", "#000000"]


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25, linewidth=0.6)
    ax.set_axisbelow(True)
    return ax


def amplification_curves(amplification: pd.DataFrame,
                         wells=None,
                         threshold: float | None = None,
                         log_y: bool = True,
                         ax=None):
    """Plot delta-Rn against cycle for each well.

    A log y-axis is the convention, because it turns the exponential phase
    into a straight line and makes the threshold crossing easy to read.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.5))

    value_col = "Delta Rn" if "Delta Rn" in amplification.columns else "Rn"
    data = amplification.dropna(subset=[value_col, "Cycle"])
    if wells is not None:
        data = data[data["Well Position"].isin(wells)]

    for i, (well, group) in enumerate(data.groupby("Well Position")):
        group = group.sort_values("Cycle")
        y = group[value_col].to_numpy(dtype=float)
        if log_y:
            # Mask non-positive values so the log axis does not drop them silently.
            y = np.where(y > 0, y, np.nan)
        ax.plot(group["Cycle"], y, lw=1.6,
                color=PALETTE[i % len(PALETTE)], label=str(well))

    if threshold is not None and threshold > 0:
        ax.axhline(threshold, color="0.35", ls="--", lw=1.0,
                   label=f"threshold ({threshold:.3g})")

    if log_y:
        ax.set_yscale("log")
    ax.set_xlabel("Cycle")
    ax.set_ylabel("ΔRn" if value_col == "Delta Rn" else "Rn")
    ax.set_title("Amplification")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    return _style(ax)


def melt_curves(melt: pd.DataFrame, wells=None, derivative: bool = True, ax=None):
    """Plot melt curves, by default as -dF/dT so peaks point upward."""
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.5))

    col = "Derivative" if (derivative and "Derivative" in melt.columns) else "Fluorescence"
    data = melt.dropna(subset=[col, "Temperature"])
    if wells is not None:
        data = data[data["Well Position"].isin(wells)]

    for i, (well, group) in enumerate(data.groupby("Well Position")):
        group = group.sort_values("Temperature")
        ax.plot(group["Temperature"], group[col], lw=1.6,
                color=PALETTE[i % len(PALETTE)], label=str(well))

    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("-dF/dT" if col == "Derivative" else "Fluorescence")
    ax.set_title("Melt curve")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    return _style(ax)


def ct_by_sample(summary: pd.DataFrame, ax=None):
    """Bar chart of mean Ct per sample, with replicate SD as error bars.

    Ct is inverted on the axis because a lower Ct means more starting
    template; plotting it raw makes the most abundant sample look smallest.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.0))

    label_col = "Sample Name" if "Sample Name" in summary.columns else summary.columns[0]
    labels = summary[label_col].astype(str)
    means = summary["ct_mean"].to_numpy(dtype=float)
    errors = np.nan_to_num(summary["ct_sd"].to_numpy(dtype=float))

    positions = np.arange(len(labels))
    ax.bar(positions, means, yerr=errors, capsize=4,
           color=PALETTE[0], alpha=0.85, edgecolor="white", linewidth=0.8)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.invert_yaxis()
    ax.set_ylabel("Ct (lower = more template)")
    ax.set_title("Mean Ct by sample")
    return _style(ax)


def standard_curve(curve, ct, copies, ax=None):
    """Scatter the standard points with the fitted line, efficiency and R^2."""
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 4.5))

    ct = np.asarray(ct, dtype=float)
    copies = np.asarray(copies, dtype=float)
    usable = np.isfinite(ct) & np.isfinite(copies) & (copies > 0)
    x = np.log10(copies[usable])

    ax.scatter(x, ct[usable], s=42, color=PALETTE[0], zorder=3)
    grid = np.linspace(x.min(), x.max(), 100)
    ax.plot(grid, curve.slope * grid + curve.intercept,
            color=PALETTE[1], lw=1.6, zorder=2)

    ax.set_xlabel("log₁₀(copies)")
    ax.set_ylabel("Ct")
    ax.set_title(
        f"Standard curve: efficiency {curve.efficiency * 100:.1f}%, "
        f"R² = {curve.r_squared:.4f}"
    )
    return _style(ax)
