#!/usr/bin/env python3
"""Analyse one or more QuantStudio exports: QC report, summary table, figures.

    python scripts/analyze_run.py data/*.xls --outdir figures

Duplicate exports of the same experiment are detected by experiment name and
only read once.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from qpcr import plots, read_runs, run_qc, summarise_replicates  # noqa: E402


def well_labels(results) -> dict[str, str]:
    """Map each well position to "sample / target" for the plot legends."""
    needed = ["Well Position", "Sample Name", "Target Name"]
    if any(c not in results.columns for c in needed):
        return {}
    return {well: f"{sample} / {target}"
            for well, sample, target in results[needed].itertuples(index=False)}


def analyse(run, outdir: Path, show_plots: bool = True) -> int:
    """Print a report for one run and write its figures. Returns failure count."""
    print("=" * 72)
    print(f"Run:        {run.name}")
    print(f"File:       {run.path.name}")
    print(f"Chemistry:  {run.chemistry}")
    print(f"Instrument: {run.metadata.get('Instrument Type', 'unknown')}")
    print(f"Wells with results: {len(run.results)}")

    flags = run_qc(run.results)
    failures = sum(1 for f in flags if f.level == "fail")

    print("\n-- Quality control --")
    if not flags:
        print("  All checks passed.")
    else:
        for flag in flags:
            print(f"  {flag}")
        print(f"\n  {failures} failure(s), {len(flags) - failures} warning(s).")

    summary = summarise_replicates(run.results)
    if not summary.empty:
        print("\n-- Ct summary --")
        print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    if show_plots:
        outdir.mkdir(parents=True, exist_ok=True)
        stem = "".join(c if c.isalnum() or c in "-_" else "_"
                       for c in run.name)[:60]

        labels = well_labels(run.results)

        if ("Well Position" in run.results.columns
                and run.results["Well Position"].astype(str)
                .str.fullmatch(r"[A-P]\d+").any()):
            ax = plots.plate_map(run.results, flags)
            ax.figure.savefig(outdir / f"{stem}_plate.png", dpi=200,
                              bbox_inches="tight")
            plt.close(ax.figure)

        if not run.amplification.empty:
            wells = (run.results["Well Position"].tolist()
                     if "Well Position" in run.results.columns else None)
            threshold = None
            if "Ct Threshold" in run.results.columns:
                values = run.results["Ct Threshold"].dropna()
                threshold = float(values.iloc[0]) if len(values) else None

            fig, ax = plt.subplots(figsize=(7, 4.5))
            plots.amplification_curves(run.amplification, wells=wells,
                                       threshold=threshold, labels=labels,
                                       ax=ax)
            fig.tight_layout()
            fig.savefig(outdir / f"{stem}_amplification.png", dpi=200)
            plt.close(fig)

        if not run.melt.empty:
            fig, ax = plt.subplots(figsize=(7, 4.5))
            plots.melt_curves(run.melt, labels=labels, ax=ax)
            fig.tight_layout()
            fig.savefig(outdir / f"{stem}_melt.png", dpi=200)
            plt.close(fig)

        if not summary.empty and summary["ct_mean"].notna().any():
            fig, ax = plt.subplots(figsize=(7, 4.0))
            plots.ct_by_sample(summary, ax=ax)
            fig.tight_layout()
            fig.savefig(outdir / f"{stem}_ct.png", dpi=200)
            plt.close(fig)

        print(f"\nFigures written to {outdir}/")

    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path,
                        help="QuantStudio .xls/.xlsx exports")
    parser.add_argument("--outdir", type=Path, default=Path("figures"))
    parser.add_argument("--no-plots", action="store_true")
    args = parser.parse_args()

    runs = read_runs(args.files)
    skipped = len(args.files) - len(runs)
    if skipped:
        print(f"note: skipped {skipped} duplicate export(s) "
              f"of an experiment already loaded.\n")

    total_failures = sum(
        analyse(run, args.outdir, show_plots=not args.no_plots) for run in runs
    )

    print("\n" + "=" * 72)
    print(f"{len(runs)} run(s) analysed, {total_failures} QC failure(s) total.")
    return 1 if total_failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
