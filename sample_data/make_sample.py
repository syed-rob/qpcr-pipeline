"""Write a made-up QuantStudio-style export, so the pipeline can be tried.

Nothing here comes from an experiment. The sample names, targets, Ct values
and curves are invented, and a fixed random seed makes the file repeatable.
The plate has two deliberate faults for the QC checks to find: one replicate
that disagrees with its group, and one well with a different melt peak.

Usage: python sample_data/make_sample.py [output.xlsx]
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from openpyxl import Workbook

SEED = 0
CYCLES = 40
THRESHOLD = 0.2
BACKGROUND = 0.001  # signal in a well with no amplification
MELT_TM = 80.0
SAMPLES = {"demo-1": 18.0, "demo-2": 22.0, "demo-3": 26.0}
TARGETS = {"gene-A": 0.0, "gene-B": 2.0}
REPLICATES = 3

PREAMBLE = [
    ("Experiment Name", "synthetic-demo"),
    ("Chemistry", "SYBR_GREEN"),
    ("Note", "Made-up data, not from an experiment"),
]


def make_wells(rng: np.random.Generator) -> list[dict]:
    """Invent one plate: three samples, two targets, triplicates and controls."""
    wells = []
    for sample, base in SAMPLES.items():
        for target, shift in TARGETS.items():
            for _ in range(REPLICATES):
                wells.append({"sample": sample, "target": target,
                              "task": "UNKNOWN",
                              "ct": base + shift + rng.normal(0, 0.08),
                              "tm": MELT_TM + rng.normal(0, 0.1)})
    for target in TARGETS:
        wells.append({"sample": "blank", "target": target, "task": "NTC",
                      "ct": None, "tm": None})

    wells[1]["ct"] += 3.0   # fault 1: a replicate three cycles late
    wells[-3]["tm"] += 6.0  # fault 2: a different product in one well

    for i, well in enumerate(wells):
        well["number"] = i + 1
        well["position"] = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1}"
    return wells


def add_sheet(book: Workbook, title: str, header: list[str], rows) -> None:
    """Add a sheet laid out like the instrument's: metadata, blank line, table."""
    sheet = book.create_sheet(title)
    for pair in PREAMBLE:
        sheet.append(pair)
    sheet.append([])
    sheet.append(header)
    for row in rows:
        sheet.append(row)


def write_sample(path: str | Path) -> Path:
    """Create the workbook at ``path`` and return the path."""
    wells = make_wells(np.random.default_rng(SEED))
    book = Workbook()
    book.remove(book.active)

    add_sheet(book, "Sample Setup",
              ["Well", "Well Position", "Sample Name", "Target Name", "Task"],
              [[w["number"], w["position"], w["sample"], w["target"], w["task"]]
               for w in wells])

    curves = []
    for w in wells:
        for cycle in range(1, CYCLES + 1):
            if w["ct"] is None:
                rn = BACKGROUND
            else:
                # Logistic growth, shifted so it crosses THRESHOLD at the Ct.
                midpoint = w["ct"] + np.log(2.0 / THRESHOLD - 1) / np.log(2)
                rn = BACKGROUND + 2.0 / (1 + 2.0 ** (midpoint - cycle))
            curves.append([w["number"], w["position"], cycle, w["target"],
                           float(rn) + 1.0, float(rn)])
    add_sheet(book, "Amplification Data",
              ["Well", "Well Position", "Cycle", "Target Name", "Rn",
               "Delta Rn"], curves)

    add_sheet(book, "Results",
              ["Well", "Well Position", "Sample Name", "Target Name", "Task",
               "CT", "Ct Threshold", "Cq Conf", "Tm1", "Amp Status"],
              [[w["number"], w["position"], w["sample"], w["target"],
                w["task"],
                "Undetermined" if w["ct"] is None else round(w["ct"], 3),
                THRESHOLD,
                None if w["ct"] is None else 0.95,
                None if w["tm"] is None else round(w["tm"], 2),
                "No Amp" if w["ct"] is None else "Amp"] for w in wells])

    melt = []
    for w in wells:
        for reading, temp in enumerate(np.arange(65.0, 95.0, 0.5), start=1):
            peak = 0.0 if w["tm"] is None else float(
                np.exp(-((temp - w["tm"]) ** 2) / 2))
            melt.append([w["number"], w["position"], reading, float(temp),
                         peak])
    add_sheet(book, "Melt Curve Raw Data",
              ["Well", "Well Position", "Reading", "Temperature",
               "Derivative"], melt)

    path = Path(path)
    book.save(path)
    return path


if __name__ == "__main__":
    default = Path(__file__).with_name("synthetic_run.xlsx")
    print(write_sample(sys.argv[1] if len(sys.argv) > 1 else default))
