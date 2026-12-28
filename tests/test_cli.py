"""Tests for the command-line report, run the way a user would run it."""

import subprocess
import sys
from pathlib import Path

import matplotlib
import pandas as pd
import pytest

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "sample_data"))

from make_sample import write_sample  # noqa: E402

matplotlib.use("Agg")

from qpcr import plots, read_run, run_qc  # noqa: E402


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return write_sample(tmp_path_factory.mktemp("cli") / "run.xlsx")


def run_cli(*args):
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "analyze_run.py"),
         *map(str, args)],
        capture_output=True, text=True, encoding="utf-8")


def test_report_lists_faults_and_exits_with_1(sample, tmp_path):
    result = run_cli(sample, "--outdir", tmp_path)
    assert result.returncode == 1, result.stderr
    assert "[FAIL] replicate_sd: demo-1 / gene-A" in result.stdout
    assert "[FAIL] melt_peak: B6" in result.stdout
    assert {p.name for p in tmp_path.glob("*.png")} == {
        "synthetic-demo_amplification.png",
        "synthetic-demo_melt.png",
        "synthetic-demo_ct.png",
        "synthetic-demo_plate.png",
    }


def test_no_plots_writes_no_figures(sample, tmp_path):
    outdir = tmp_path / "figures"
    run_cli(sample, "--outdir", outdir, "--no-plots")
    assert not outdir.exists()


def test_duplicate_export_is_reported(sample, tmp_path):
    copy = tmp_path / "copy.xlsx"
    copy.write_bytes(sample.read_bytes())
    result = run_cli(sample, copy, "--no-plots")
    assert "skipped 1 duplicate export(s)" in result.stdout
    assert "1 run(s) analysed" in result.stdout


def test_replicates_share_one_legend_entry():
    curves = pd.DataFrame({
        "Well Position": ["A1", "A1", "A2", "A2"],
        "Cycle": [1, 2, 1, 2],
        "Delta Rn": [0.1, 0.2, 0.1, 0.2],
    })
    ax = plots.amplification_curves(
        curves, labels={"A1": "demo / gene", "A2": "demo / gene"})
    names = [text.get_text() for text in ax.get_legend().get_texts()]
    plots.plt.close(ax.figure)
    assert names == ["demo / gene"]


def test_plate_map_marks_flagged_wells(sample):
    results = read_run(sample).results
    status = plots.well_status(results, run_qc(results))
    by_level = {level: {w for w, s in status.items() if s == level}
                for level in ("fail", "warn")}
    # The whole disagreeing replicate group, and the well with the odd melt.
    assert by_level["fail"] == {"A1", "A2", "A3", "B6"}
    assert by_level["warn"] == {"B7", "B8"}

    ax = plots.plate_map(results, run_qc(results))
    drawn = [t.get_text() for t in ax.texts]
    plots.plt.close(ax.figure)
    assert len(drawn) == 20
    assert drawn.count("–") == 2


def test_export_without_a_results_table_exits_with_1(tmp_path):
    path = tmp_path / "empty.xlsx"
    pd.DataFrame([["Experiment Name", "empty"]]).to_excel(
        path, sheet_name="Results", header=False, index=False)
    result = run_cli(path, "--no-plots")
    assert result.returncode == 1, result.stderr
    assert "[FAIL] results: run" in result.stdout
    assert "All checks passed" not in result.stdout
