"""Quantification maths for qPCR: standard curves, copy number, relative abundance.

Every function here takes plain numbers or DataFrames and returns plain
numbers or DataFrames, so each one can be checked by hand against a worked
example. The tests do exactly that.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

AVOGADRO = 6.022e23
# Average molar mass of one base pair of double-stranded DNA, in g/mol.
MW_PER_BP = 650.0


@dataclass
class StandardCurve:
    """Linear fit of Ct against log10(copy number)."""

    slope: float
    intercept: float
    r_squared: float
    n_points: int

    @property
    def efficiency(self) -> float:
        """Amplification efficiency as a fraction (0.95 means 95%).

        A perfect reaction doubles every cycle, which gives a slope of
        -log10(2) ** -1 = -3.3219 and an efficiency of 1.0.
        """
        return 10 ** (-1 / self.slope) - 1

    @property
    def is_acceptable(self) -> bool:
        """MIQE-style acceptance: 90-110% efficiency and R^2 above 0.98."""
        return 0.90 <= self.efficiency <= 1.10 and self.r_squared > 0.98

    def copies_from_ct(self, ct: float | np.ndarray):
        """Invert the curve to estimate copy number from a Ct value."""
        return 10 ** ((np.asarray(ct, dtype=float) - self.intercept) / self.slope)


def copies_per_ul(concentration_ng_ul: float, amplicon_length_bp: int) -> float:
    """Copy number of a purified standard, from concentration and length.

    copies/uL = (ng/uL * 6.022e23) / (length_bp * 1e9 * 650)

    The 1e9 converts nanograms to grams. 650 g/mol is the usual average mass
    of one base pair of double-stranded DNA.
    """
    if amplicon_length_bp <= 0:
        raise ValueError("amplicon length must be positive")
    if concentration_ng_ul < 0:
        raise ValueError("concentration cannot be negative")
    return (concentration_ng_ul * AVOGADRO) / (
        amplicon_length_bp * 1e9 * MW_PER_BP
    )


def fit_standard_curve(ct: np.ndarray, copies: np.ndarray) -> StandardCurve:
    """Least-squares fit of Ct against log10(copies).

    Wells with an undetermined Ct (NaN) and non-positive copy numbers are
    dropped before fitting, because log10 is undefined for them.
    """
    ct = np.asarray(ct, dtype=float)
    copies = np.asarray(copies, dtype=float)

    usable = np.isfinite(ct) & np.isfinite(copies) & (copies > 0)
    if usable.sum() < 3:
        raise ValueError(
            f"need at least 3 usable standard points, got {int(usable.sum())}"
        )

    x = np.log10(copies[usable])
    y = ct[usable]

    slope, intercept = np.polyfit(x, y, 1)

    predicted = slope * x + intercept
    ss_res = float(np.sum((y - predicted) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r_squared = 1.0 if ss_tot == 0 else 1 - ss_res / ss_tot

    return StandardCurve(
        slope=float(slope),
        intercept=float(intercept),
        r_squared=float(r_squared),
        n_points=int(usable.sum()),
    )


def delta_ct(target_ct: float | np.ndarray,
             reference_ct: float | np.ndarray):
    """Ct(target) - Ct(reference), the first step of relative quantification."""
    return np.asarray(target_ct, dtype=float) - np.asarray(
        reference_ct, dtype=float
    )


def relative_abundance(dct: float | np.ndarray):
    """2^-dCt: abundance of a target relative to its reference.

    One cycle of difference is a twofold difference in starting template, so
    a dCt of 0 gives 1.0 and a dCt of 1 gives 0.5.
    """
    return 2.0 ** (-np.asarray(dct, dtype=float))


def fold_change(ddct: float | np.ndarray):
    """2^-ddCt: the Livak fold change between a sample and a calibrator."""
    return 2.0 ** (-np.asarray(ddct, dtype=float))


def summarise_replicates(results: pd.DataFrame,
                         group_cols=("Sample Name", "Target Name")
                         ) -> pd.DataFrame:
    """Collapse technical replicates to a mean, SD and count per group.

    The instrument writes its own Ct Mean and Ct SD, but it computes them
    before any wells are excluded. Recomputing here means QC exclusions
    actually affect the summary.
    """
    group_cols = [c for c in group_cols if c in results.columns]
    if not group_cols or "Ct" not in results.columns:
        return pd.DataFrame()

    grouped = results.groupby(group_cols, dropna=False)["Ct"]
    summary = grouped.agg(
        ct_mean="mean",
        ct_sd="std",
        n_wells="size",
        n_detected="count",
    ).reset_index()
    summary["n_undetermined"] = summary["n_wells"] - summary["n_detected"]
    return summary
