"""A small pipeline for QuantStudio qPCR exports: parse, QC, quantify, plot."""

from .parser import Run, read_run, read_runs
from .qc import Flag, run_all as run_qc
from .quant import (
    StandardCurve,
    copies_per_ul,
    delta_ct,
    fit_standard_curve,
    fold_change,
    relative_abundance,
    summarise_replicates,
)

__version__ = "0.1.0"

__all__ = [
    "Run", "read_run", "read_runs",
    "Flag", "run_qc",
    "StandardCurve", "copies_per_ul", "fit_standard_curve",
    "delta_ct", "relative_abundance", "fold_change", "summarise_replicates",
]
