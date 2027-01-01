"""Tests for the QC checks.

Each test builds the smallest plate that should trigger (or not trigger) one
check, so a failure points at a single rule.
"""

import numpy as np
import pandas as pd
import pytest

from qpcr.qc import (
    check_amp_status,
    check_controls,
    check_cq_confidence,
    check_melt_peaks,
    check_replicate_spread,
    check_sample_names,
    run_all,
)


def plate(**columns) -> pd.DataFrame:
    """Build a small results table, filling in sensible defaults."""
    n = len(next(iter(columns.values())))
    base = {
        "Well Position": [f"A{i + 1}" for i in range(n)],
        "Sample Name": ["demo-1"] * n,
        "Target Name": ["gene-A"] * n,
        "Task": ["UNKNOWN"] * n,
        "Ct": [20.0] * n,
    }
    base.update(columns)
    return pd.DataFrame(base)


class TestReplicateSpread:
    def test_tight_replicates_pass(self):
        assert check_replicate_spread(plate(Ct=[20.0, 20.2, 20.1])) == []

    def test_wide_replicates_fail(self):
        flags = check_replicate_spread(plate(Ct=[10.0, 20.0, 30.0]))
        assert len(flags) == 1
        assert flags[0].level == "fail"
        assert "Ct SD" in flags[0].message

    def test_single_well_cannot_have_spread(self):
        assert check_replicate_spread(plate(Ct=[20.0])) == []

    def test_undetermined_wells_are_ignored(self):
        assert check_replicate_spread(plate(Ct=[20.0, 20.1, np.nan])) == []


class TestMeltPeaks:
    def test_consistent_tm_passes(self):
        assert check_melt_peaks(plate(Tm1=[80.1, 80.3, 80.2, 80.4])) == []

    def test_outlying_tm_fails(self):
        # Three wells near 80 C and one at 86 C: the odd one is a different product.
        flags = check_melt_peaks(plate(Tm1=[80.1, 80.3, 85.9, 80.2]))
        assert len(flags) == 1
        assert flags[0].where == "A3"
        assert "different product" in flags[0].message

    def test_second_peak_fails(self):
        flags = check_melt_peaks(
            plate(Tm1=[80.0, 80.1], Tm2=[np.nan, 74.0]))
        assert any("second melt peak" in f.message for f in flags)


class TestControls:
    def test_missing_ntc_warns(self):
        flags = check_controls(plate(Ct=[20.0, 20.1]))
        assert len(flags) == 1
        assert flags[0].level == "warn"
        assert "no no-template control" in flags[0].message

    def test_clean_ntc_passes(self):
        df = plate(Task=["UNKNOWN", "NTC"], Ct=[20.0, np.nan])
        assert check_controls(df) == []

    def test_amplifying_ntc_fails(self):
        df = plate(Task=["UNKNOWN", "NTC"], Ct=[20.0, 28.0])
        flags = check_controls(df)
        assert len(flags) == 1
        assert flags[0].level == "fail"
        assert "contamination" in flags[0].message


class TestAnnotationAndInstrumentFlags:
    def test_placeholder_names_warn(self):
        df = plate(**{"Sample Name": ["Sample 1", "Sample 1"],
                      "Target Name": ["Target 1", "Target 1"]})
        flags = check_sample_names(df)
        assert len(flags) == 2
        assert all(f.check == "annotation" for f in flags)

    def test_real_names_pass(self):
        assert check_sample_names(plate(Ct=[20.0, 20.1])) == []

    def test_no_amp_status_warns(self):
        flags = check_amp_status(plate(**{"Amp Status": ["Amp", "No Amp"]}))
        assert len(flags) == 1
        assert flags[0].where == "A2"

    def test_low_confidence_warns(self):
        flags = check_cq_confidence(plate(**{"Cq Conf": [0.95, 0.20]}))
        assert len(flags) == 1
        assert "0.20" in flags[0].message


class TestRunAll:
    def test_failures_are_listed_before_warnings(self):
        df = plate(
            Ct=[10.0, 30.0],
            Tm1=[80.0, 86.0],
            **{"Cq Conf": [0.5, 0.5], "Amp Status": ["Amp", "No Amp"]},
        )
        flags = run_all(df)
        levels = [f.level for f in flags]
        assert "fail" in levels and "warn" in levels
        assert levels.index("fail") < levels.index("warn")

    def test_clean_plate_only_warns_about_missing_ntc(self):
        df = plate(
            Ct=[20.0, 20.1, 20.2],
            Tm1=[80.0, 80.1, 80.0],
            **{"Cq Conf": [0.95, 0.96, 0.94], "Amp Status": ["Amp"] * 3},
        )
        flags = run_all(df)
        assert [f.check for f in flags] == ["controls"]

    @pytest.mark.parametrize("name, loose, check", [
        ("min_cq_confidence", 0.1, "cq_confidence"),
        ("max_replicate_sd", 50.0, "replicate_sd"),
        ("max_tm_spread", 50.0, "melt_peak"),
        ("ntc_min_ct", 5.0, "controls"),
    ])
    def test_each_threshold_can_be_overridden(self, name, loose, check):
        df = plate(
            Ct=[20.0, 25.0, 20.0],
            Tm1=[80.0, 86.0, 80.0],
            Task=["UNKNOWN", "UNKNOWN", "NTC"],
            **{"Cq Conf": [0.5, 0.95, 0.95]},
        )
        assert check in {f.check for f in run_all(df)}
        assert check not in {f.check for f in run_all(df, **{name: loose})}

    def test_misspelled_threshold_is_an_error(self):
        with pytest.raises(TypeError, match="max_replicate_std"):
            run_all(plate(Ct=[20.0, 25.0]), max_replicate_std=9)


def test_empty_results_fail_instead_of_passing():
    flags = run_all(pd.DataFrame())
    assert [(f.level, f.check) for f in flags] == [("fail", "results")]


def test_missing_ct_column_fails():
    flags = run_all(pd.DataFrame({"Well Position": ["A1"]}))
    assert [(f.level, f.check) for f in flags] == [("fail", "results")]
