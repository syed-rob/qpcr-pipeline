"""End-to-end test: write the made-up export, read it back, and check it."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "sample_data"))

from make_sample import write_sample  # noqa: E402

from qpcr import read_run, read_runs, run_qc, summarise_replicates  # noqa: E402


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return write_sample(tmp_path_factory.mktemp("sample") / "run.xlsx")


def test_tables_are_found_below_the_preamble(sample):
    run = read_run(sample)
    assert run.name == "synthetic-demo"
    assert len(run.results) == 20
    assert len(run.amplification) == 20 * 40
    assert run.results["Ct"].isna().sum() == 2  # the two blanks


def test_replicates_are_summarised(sample):
    summary = summarise_replicates(read_run(sample).results)
    row = summary[(summary["Sample Name"] == "demo-2")
                  & (summary["Target Name"] == "gene-A")].iloc[0]
    assert row["n_detected"] == 3
    assert row["ct_mean"] == pytest.approx(21.0, abs=0.3)


def test_qc_finds_exactly_the_two_planted_faults(sample):
    failures = [f for f in run_qc(read_run(sample).results)
                if f.level == "fail"]
    assert sorted(f.check for f in failures) == ["melt_peak", "replicate_sd"]


def test_a_re_exported_run_is_skipped(sample, tmp_path):
    copy = tmp_path / "again.xlsx"
    copy.write_bytes(sample.read_bytes())
    assert len(read_runs([sample, copy])) == 1
