"""Regenerate every image in the README from made-up data.

    python docs/make_images.py

The plots come from the same command-line script a user runs, applied to the
run that ``sample_data/make_sample.py`` invents. Nothing is from an experiment.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "docs" / "images"
sys.path[:0] = [str(ROOT), str(ROOT / "sample_data")]

from make_sample import THRESHOLD, write_sample  # noqa: E402

from qpcr import fit_standard_curve, plots, read_run  # noqa: E402

plt.rcParams["font.family"] = "DejaVu Sans"

NAVY = "#0a101f"
SKY = "#56B4E9"
INK = "#1b2333"
MUTED = "#5b6475"


def cover(run) -> None:
    """Title banner with the sample run's amplification curves."""
    fig = plt.figure(figsize=(16, 5.2), facecolor=NAVY)
    fig.text(0.035, 0.76, "qPCR Pipeline", color="white", fontsize=42,
             fontweight="bold")
    fig.text(0.035, 0.63, "From raw instrument export to checked results",
             color=SKY, fontsize=22)
    fig.text(0.035, 0.44, "Reads QuantStudio workbooks, flags bad wells,\n"
             "summarises the plate and draws the figures",
             color="#c4ccdb", fontsize=16, linespacing=1.6)
    fig.text(0.035, 0.15, "Python   ·   pandas   ·   NumPy   ·   "
             "6 quality checks   ·   tested with pytest",
             color="#8d97ab", fontsize=14)

    ax = fig.add_axes((0.55, 0.17, 0.41, 0.68), facecolor=NAVY)
    ct = run.results.set_index("Well Position")["Ct"].dropna().sort_values()
    shades = plt.get_cmap("cool")(np.linspace(0.05, 0.85, len(ct)))
    for (well, _), shade in zip(ct.items(), shades):
        curve = run.amplification[run.amplification["Well Position"] == well]
        for width, alpha in ((7, 0.07), (1.8, 0.95)):  # soft glow, then line
            ax.plot(curve["Cycle"], curve["Delta Rn"], color=shade, lw=width,
                    alpha=alpha, solid_capstyle="round")
    ax.axhline(THRESHOLD, color="white", lw=1.1, ls=(0, (5, 5)), alpha=0.6)
    ax.text(1, THRESHOLD + 0.05, "threshold", color="#c4ccdb", fontsize=12)
    ax.set_xlim(1, 40)
    ax.set_ylim(-0.03, 2.1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    fig.text(0.755, 0.075, "Fluorescence over 40 cycles, from made-up data",
             color="#8d97ab", fontsize=12, ha="center")
    fig.savefig(IMAGES / "cover.png", dpi=110, facecolor=NAVY)
    plt.close(fig)


def pipeline_diagram() -> None:
    """The five stages, with the module that does each one."""
    stages = [
        ("Export", ".xls or .xlsx",
         ["QuantStudio workbook", "Ct, melt, raw curves", "Metadata rows on top"]),
        ("Parse", "parser.py",
         ["Finds each header row", "Handles 4 Ct spellings",
          "Skips duplicate runs"]),
        ("Check", "qc.py",
         ["Replicate spread", "Melt peaks, controls", "Confidence, names"]),
        ("Quantify", "quant.py",
         ["Standard curves", "Copies per µL", "ΔCt and ΔΔCt"]),
        ("Report", "analyze_run.py",
         ["Flags and Ct table", "Four figures", "Exit code for scripts"]),
    ]
    fig, ax = plt.subplots(figsize=(16, 4.3), facecolor="white")
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 4.3)
    ax.axis("off")
    width, gap = 2.72, 0.5
    for i, (title, module, lines) in enumerate(stages):
        x = 0.2 + i * (width + gap)
        ax.add_patch(FancyBboxPatch(
            (x, 0.4), width, 3.4, boxstyle="round,pad=0,rounding_size=0.14",
            facecolor="#f4f7fb", edgecolor="#d5dce8", lw=1.4))
        ax.add_patch(plt.Circle((x + 0.42, 3.3), 0.22, color="#0072B2"))
        ax.text(x + 0.42, 3.29, str(i + 1), color="white", fontsize=13,
                fontweight="bold", ha="center", va="center")
        ax.text(x + 0.8, 3.29, title, color=INK, fontsize=18,
                fontweight="bold", va="center")
        ax.text(x + 0.22, 2.68, module, color="#0072B2", fontsize=12.5,
                family="DejaVu Sans Mono", va="center")
        for j, line in enumerate(lines):
            ax.text(x + 0.22, 2.08 - j * 0.48, line, color=MUTED,
                    fontsize=13, va="center")
        if i:
            ax.annotate("", (x - 0.06, 2.1), (x - gap + 0.06, 2.1),
                        arrowprops={"arrowstyle": "-|>", "color": MUTED,
                                    "lw": 1.8, "mutation_scale": 16})
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(IMAGES / "pipeline.png", dpi=110)
    plt.close(fig)


def standard_curve() -> None:
    """Fit an invented tenfold dilution series, in triplicate."""
    rng = np.random.default_rng(1)
    copies = np.repeat(10.0 ** np.arange(2, 8), 3)
    ct = 38.5 - 3.38 * np.log10(copies) + rng.normal(0, 0.12, len(copies))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    plots.standard_curve(fit_standard_curve(ct, copies), ct, copies, ax=ax)
    fig.tight_layout()
    fig.savefig(IMAGES / "standard_curve.png", dpi=200)
    plt.close(fig)


def main() -> None:
    IMAGES.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        sample = write_sample(Path(folder) / "synthetic_run.xlsx")
        # Exit status 1 is expected: the sample has two planted faults.
        report = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "analyze_run.py"),
             str(sample), "--outdir", folder],
            stdout=subprocess.DEVNULL)
        if report.returncode not in (0, 1):
            raise SystemExit("the report script failed")
        for source, name in (("amplification", "amplification"),
                             ("melt", "melt"), ("ct", "ct_by_sample"),
                             ("plate", "plate_map")):
            shutil.copyfile(Path(folder) / f"synthetic-demo_{source}.png",
                            IMAGES / f"{name}.png")
        cover(read_run(sample))
    pipeline_diagram()
    standard_curve()


if __name__ == "__main__":
    main()
