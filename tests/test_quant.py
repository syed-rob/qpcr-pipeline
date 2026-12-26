"""Tests for the quantification maths.

Every expected value here is worked out by hand from the definition of the
quantity, not from a previous run of this code, so the tests can catch a
wrong implementation rather than just a changed one.
"""

import numpy as np
import pandas as pd
import pytest

from qpcr.quant import (
    copies_per_ul,
    delta_ct,
    fit_standard_curve,
    fold_change,
    relative_abundance,
    summarise_replicates,
)


class TestCopiesPerUl:
    def test_matches_hand_calculation(self):
        # 1 ng/uL of a 150 bp amplicon:
        #   (1 * 6.022e23) / (150 * 1e9 * 650) = 6.176e9 copies/uL
        expected = (1.0 * 6.022e23) / (150 * 1e9 * 650)
        assert copies_per_ul(1.0, 150) == pytest.approx(expected)
        assert copies_per_ul(1.0, 150) == pytest.approx(6.176e9, rel=1e-3)

    def test_scales_linearly_with_concentration(self):
        assert copies_per_ul(4.0, 300) == pytest.approx(
            4 * copies_per_ul(1.0, 300))

    def test_inversely_proportional_to_length(self):
        # Twice the amplicon length, half the copies for the same mass.
        assert copies_per_ul(1.0, 600) == pytest.approx(
            copies_per_ul(1.0, 300) / 2)

    def test_zero_concentration_gives_zero(self):
        assert copies_per_ul(0.0, 150) == 0.0

    def test_rejects_bad_input(self):
        with pytest.raises(ValueError):
            copies_per_ul(1.0, 0)
        with pytest.raises(ValueError):
            copies_per_ul(-1.0, 150)


class TestStandardCurve:
    def test_perfect_doubling_gives_100_percent_efficiency(self):
        # A reaction that doubles each cycle moves one Ct per log2 of
        # template, which is -log10(2)**-1 = -3.3219 cycles per log10.
        copies = np.array([1e7, 1e6, 1e5, 1e4, 1e3])
        ct = 40 - 3.321928 * np.log10(copies)

        curve = fit_standard_curve(ct, copies)

        assert curve.slope == pytest.approx(-3.321928, rel=1e-4)
        assert curve.efficiency == pytest.approx(1.0, abs=1e-4)
        assert curve.r_squared == pytest.approx(1.0, abs=1e-9)
        assert curve.n_points == 5
        assert curve.is_acceptable

    def test_shallow_slope_is_over_efficient_and_rejected(self):
        # A slope of -3.0 implies 115% efficiency, outside the 90-110% window.
        copies = np.array([1e6, 1e5, 1e4, 1e3])
        ct = 35 - 3.0 * np.log10(copies)

        curve = fit_standard_curve(ct, copies)

        assert curve.efficiency > 1.10
        assert not curve.is_acceptable

    def test_round_trip_recovers_copy_number(self):
        copies = np.array([1e7, 1e6, 1e5, 1e4])
        ct = 40 - 3.321928 * np.log10(copies)
        curve = fit_standard_curve(ct, copies)

        recovered = curve.copies_from_ct(ct)

        np.testing.assert_allclose(recovered, copies, rtol=1e-6)

    def test_undetermined_wells_are_dropped(self):
        copies = np.array([1e6, 1e5, 1e4, 1e3])
        ct = np.array([20.0, 23.3, 26.6, np.nan])

        curve = fit_standard_curve(ct, copies)

        assert curve.n_points == 3

    def test_too_few_points_raises(self):
        with pytest.raises(ValueError, match="at least 3"):
            fit_standard_curve(np.array([20.0, 23.0]), np.array([1e5, 1e4]))


class TestRelativeQuantification:
    def test_equal_ct_means_equal_abundance(self):
        assert relative_abundance(delta_ct(25.0, 25.0)) == pytest.approx(1.0)

    def test_one_cycle_later_is_half_as_abundant(self):
        # Ct one cycle higher means half the starting template.
        assert relative_abundance(delta_ct(26.0, 25.0)) == pytest.approx(0.5)

    def test_three_cycles_earlier_is_eightfold(self):
        assert relative_abundance(delta_ct(22.0, 25.0)) == pytest.approx(8.0)

    def test_fold_change_is_symmetric(self):
        assert fold_change(2.0) * fold_change(-2.0) == pytest.approx(1.0)

    def test_works_elementwise_on_arrays(self):
        dct = np.array([0.0, 1.0, -1.0])
        np.testing.assert_allclose(relative_abundance(dct), [1.0, 0.5, 2.0])


class TestSummariseReplicates:
    def test_means_and_counts_undetermined_wells(self):
        results = pd.DataFrame({
            "Sample Name": ["A", "A", "A", "B", "B"],
            "Target Name": ["gene-A"] * 5,
            "Ct": [20.0, 21.0, np.nan, 30.0, 30.0],
        })

        summary = summarise_replicates(results).set_index("Sample Name")

        assert summary.loc["A", "ct_mean"] == pytest.approx(20.5)
        assert summary.loc["A", "n_wells"] == 3
        assert summary.loc["A", "n_detected"] == 2
        assert summary.loc["A", "n_undetermined"] == 1
        assert summary.loc["B", "ct_sd"] == pytest.approx(0.0)

    def test_returns_empty_without_ct_column(self):
        assert summarise_replicates(pd.DataFrame({"Sample Name": ["A"]})).empty
