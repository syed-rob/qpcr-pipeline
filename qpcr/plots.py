"""Figures for a qPCR run: amplification curves, melt curves, Ct summaries.

All functions take a matplotlib Axes so figures can be composed, and return
the Axes. Styling is deliberately plain so the figures drop into a report or
a slide without looking like a screenshot of instrument software.
"""

from __future__ import annotations

import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# A colourblind-safe qualitative palette (Okabe-Ito).
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#F0E442", "#000000"]


# Plate-map fill, text colour and legend name for each quality-control level.
STATUS = {"ok": ("#DCEBF5", "0.15", "no flag"),
          "warn": ("#F5C76B", "0.15", "warning"),
          "fail": ("#B84A00", "white", "failure")}


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25, linewidth=0.6)
    ax.set_axisbelow(True)
    return ax


def _plot_wells(ax, data: pd.DataFrame, x: str, y: str, labels=None):
    """Draw one line per well, coloured by label.

    ``labels`` maps a well position to a name such as "sample / target".
    Wells that share a label share a colour and a single legend entry, so a
    full plate of replicates stays readable. Without it, each well is its own
    label.
    """
    labels = labels or {}
    colours: dict[str, str] = {}
    for well, group in data.groupby("Well Position", sort=False):
        label = str(labels.get(well, well))
        is_new = label not in colours
        if is_new:
            colours[label] = PALETTE[len(colours) % len(PALETTE)]
        group = group.sort_values(x)
        ax.plot(group[x], group[y], lw=1.6, color=colours[label],
                label=label if is_new else "_nolegend_")


def _legend_outside(ax):
    """Place the legend beside the axes, where it cannot cover a curve."""
    ax.legend(frameon=False, fontsize=8, loc="upper left",
              bbox_to_anchor=(1.01, 1.0))


def amplification_curves(amplification: pd.DataFrame,
                         wells=None,
                         threshold: float | None = None,
                         log_y: bool = True,
                         labels=None,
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

    if log_y:
        # Mask non-positive values so the log axis does not drop them silently.
        data = data.assign(**{value_col: data[value_col].where(data[value_col] > 0)})
    _plot_wells(ax, data, "Cycle", value_col, labels)

    if threshold is not None and threshold > 0:
        ax.axhline(threshold, color="0.35", ls="--", lw=1.0,
                   label=f"threshold ({threshold:.3g})")

    if log_y:
        ax.set_yscale("log")
    ax.set_xlabel("Cycle")
    ax.set_ylabel("ΔRn" if value_col == "Delta Rn" else "Rn")
    ax.set_title("Amplification")
    _legend_outside(ax)
    return _style(ax)


def melt_curves(melt: pd.DataFrame, wells=None, derivative: bool = True,
                labels=None, ax=None):
    """Plot melt curves, by default as -dF/dT so peaks point upward."""
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.5))

    col = "Derivative" if (derivative and "Derivative" in melt.columns) else "Fluorescence"
    data = melt.dropna(subset=[col, "Temperature"])
    if wells is not None:
        data = data[data["Well Position"].isin(wells)]

    _plot_wells(ax, data, "Temperature", col, labels)

    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("-dF/dT" if col == "Derivative" else "Fluorescence")
    ax.set_title("Melt curve")
    _legend_outside(ax)
    return _style(ax)


def ct_by_sample(summary: pd.DataFrame, ax=None):
    """Mean Ct for each sample and target, with replicate SD as error bars.

    Points are used rather than bars because Ct has no meaningful zero. The
    axis is inverted because a lower Ct means more starting template. Groups
    where nothing amplified have no Ct and are left out.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4.0))

    data = summary.dropna(subset=["ct_mean"])
    sample_col = "Sample Name" if "Sample Name" in data.columns else data.columns[0]
    samples = list(dict.fromkeys(data[sample_col].astype(str)))
    has_targets = "Target Name" in data.columns and sample_col != "Target Name"
    groups = (list(data.groupby("Target Name", sort=False)) if has_targets
              else [(None, data)])

    for i, (target, group) in enumerate(groups):
        # Offset the targets slightly so their error bars do not overlap.
        offset = (i - (len(groups) - 1) / 2) * 0.15
        positions = [samples.index(str(v)) + offset for v in group[sample_col]]
        ax.errorbar(positions, group["ct_mean"], yerr=group["ct_sd"].fillna(0),
                    fmt="o", ms=7, capsize=4, lw=1.4,
                    color=PALETTE[i % len(PALETTE)],
                    label=None if target is None else str(target))

    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples)
    ax.set_xlim(-0.5, len(samples) - 0.5)
    ax.invert_yaxis()
    ax.set_ylabel("Mean Ct (lower = more template)")
    ax.set_title("Mean Ct by sample")
    if has_targets:
        _legend_outside(ax)
    return _style(ax)


def well_status(results: pd.DataFrame, flags) -> dict[str, str]:
    """Map each well to "ok", "warn" or "fail", from the QC flags.

    A flag names either one well or a replicate group ("sample / target"). A
    group flag marks every well in the group. Flags about the whole run belong
    to no well and are ignored here.
    """
    group_cols = [c for c in ("Sample Name", "Target Name")
                  if c in results.columns]
    status = {}
    for _, row in results.iterrows():
        well = str(row["Well Position"])
        names = {well, " / ".join(str(row[c]) for c in group_cols)}
        levels = {f.level for f in flags if f.where in names}
        status[well] = ("fail" if "fail" in levels
                        else "warn" if "warn" in levels else "ok")
    return status


def plate_map(results: pd.DataFrame, flags=(), ax=None):
    """Draw the plate with each well's Ct, coloured by its worst QC flag.

    Only the rows up to the last one used are drawn. A dash marks a well with
    no Ct.
    """
    wells = {}
    for _, row in results.iterrows():
        match = re.fullmatch(r"([A-P])(\d+)", str(row["Well Position"]))
        if match:
            wells[match[0]] = ("ABCDEFGHIJKLMNOP".index(match[1]),
                               int(match[2]) - 1, row.get("Ct"))
    if not wells:
        raise ValueError("no well positions to draw")
    n_rows = max(r for r, _, _ in wells.values()) + 1
    n_cols = 12 if max(c for _, c, _ in wells.values()) < 12 else 24

    if ax is None:
        _, ax = plt.subplots(figsize=(0.7 * n_cols + 0.6, 0.7 * n_rows + 1.3))

    for r in range(n_rows):
        for c in range(n_cols):
            ax.add_patch(plt.Circle((c, r), 0.43, fc="white", ec="0.85"))
    status = well_status(results, flags)
    for well, (r, c, ct) in wells.items():
        fill, ink, _ = STATUS[status[well]]
        ax.add_patch(plt.Circle((c, r), 0.43, fc=fill, ec="0.4", lw=0.8))
        ax.text(c, r, "–" if pd.isna(ct) else f"{float(ct):.1f}",
                ha="center", va="center", fontsize=9, color=ink)

    ax.set_xlim(-0.6, n_cols - 0.4)
    ax.set_ylim(n_rows - 0.4, -0.6)
    ax.set_aspect("equal")
    ax.set_xticks(range(n_cols), range(1, n_cols + 1))
    ax.set_yticks(range(n_rows), "ABCDEFGHIJKLMNOP"[:n_rows])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.set_title("Plate map: Ct per well, coloured by quality control")
    handles = [plt.Line2D([], [], marker="o", ls="", ms=9, mfc=fill,
                          mec="0.4", label=name)
               for fill, _, name in STATUS.values()]
    ax.legend(handles=handles, frameon=False, fontsize=9, ncols=3,
              loc="upper center", bbox_to_anchor=(0.5, -0.02))
    return ax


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
