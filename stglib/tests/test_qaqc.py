import warnings

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from stglib.core import qaqc


def make_ts(values):
    """1-D time-series Dataset"""
    ds = xr.Dataset()
    ds["time"] = xr.DataArray(
        pd.date_range("2020-01-01", periods=len(values), freq="1min"), dims="time"
    )
    ds["v"] = xr.DataArray(np.array(values, dtype=float), dims="time")
    return ds


def make_burst(arr):
    """Build a 2-D (time, sample) burst Dataset"""
    arr = np.asarray(arr, dtype=float)
    ntime, nsample = arr.shape
    ds = xr.Dataset()
    ds["time"] = xr.DataArray(
        pd.date_range("2020-01-01", periods=ntime, freq="1h"), dims="time"
    )
    ds["sample"] = xr.DataArray(np.arange(nsample), dims="sample")
    ds["v"] = xr.DataArray(arr, dims=("time", "sample"))
    return ds


class TestTrimMinMax:
    def test_trim_min(self):
        ds = make_ts([1, 2, 3, 4, 5])
        ds.attrs["v_min"] = 3
        result = qaqc.trim_min(ds, "v")
        expected = np.array([np.nan, np.nan, 3.0, 4.0, 5.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_max(self):
        ds = make_ts([1, 2, 3, 4, 5])
        ds.attrs["v_max"] = 3
        result = qaqc.trim_max(ds, "v")
        expected = np.array([1.0, 2.0, 3.0, np.nan, np.nan])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_min_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        result = qaqc.trim_min(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 3.0]))
        assert "note" not in result["v"].attrs

    def test_trim_max_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        result = qaqc.trim_max(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 3.0]))
        assert "note" not in result["v"].attrs

    def test_trim_min_boundary_inclusive(self):
        # keep values equal to the threshold (cond is >=)
        ds = make_ts([2, 3, 4])
        ds.attrs["v_min"] = 3
        result = qaqc.trim_min(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([np.nan, 3.0, 4.0]))


class TestTrimDiff:
    def test_trim_max_diff(self):
        # a single upward jump of 7 (3 -> 10) exceeds the threshold of 2.
        # ediff1d uses to_begin=0 so the first point is never flagged.
        ds = make_ts([1, 2, 3, 10, 11])
        ds.attrs["v_max_diff"] = 2
        result = qaqc.trim_max_diff(ds, "v")
        expected = np.array([1.0, 2.0, 3.0, np.nan, 11.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_min_diff(self):
        # a single downward jump of -7 (8 -> 1) is below the threshold of -2
        ds = make_ts([10, 9, 8, 1, 0])
        ds.attrs["v_min_diff"] = -2
        result = qaqc.trim_min_diff(ds, "v")
        expected = np.array([10.0, 9.0, 8.0, np.nan, 0.0])
        np.testing.assert_array_equal(result["v"].values, expected)

    def test_trim_maxabs_diff_flags_both_directions(self):
        # abs diff catches both the up-step (3->10) and the down-step (10->3)
        ds = make_ts([1, 2, 3, 10, 3])
        ds.attrs["v_maxabs_diff"] = 5
        result = qaqc.trim_maxabs_diff(ds, "v")
        expected = np.array([1.0, 2.0, 3.0, np.nan, np.nan])
        np.testing.assert_array_equal(result["v"].values, expected)

    def test_trim_max_diff_noop_without_attr(self):
        ds = make_ts([1, 2, 10])
        result = qaqc.trim_max_diff(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 10.0]))
        assert "note" not in result["v"].attrs


class TestTrimMedDiff:
    def test_default_kernel_removes_spike(self):
        # a single spike in an otherwise flat series is removed; neighbors survive
        ds = make_ts([1, 1, 1, 50, 1, 1, 1])
        ds.attrs["v_med_diff"] = 5
        result = qaqc.trim_med_diff(ds, "v")
        expected = np.array([1.0, 1.0, 1.0, np.nan, 1.0, 1.0, 1.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_int_kernel_size(self):
        ds = make_ts([1, 1, 1, 50, 1, 1, 1])
        ds.attrs["v_med_diff"] = 5
        ds.attrs["kernel_size"] = 3
        result = qaqc.trim_med_diff(ds, "v")
        expected = np.array([1.0, 1.0, 1.0, np.nan, 1.0, 1.0, 1.0])
        np.testing.assert_array_equal(result["v"].values, expected)

    def test_dim_and_size_kernel_list(self):
        # kernel_size given as ['dim', size]
        ds = make_ts([1, 1, 1, 50, 1, 1, 1])
        ds.attrs["v_med_diff"] = 5
        ds.attrs["kernel_size"] = ["time", 3]
        result = qaqc.trim_med_diff(ds, "v")
        expected = np.array([1.0, 1.0, 1.0, np.nan, 1.0, 1.0, 1.0])
        np.testing.assert_array_equal(result["v"].values, expected)

    def test_burst_data_uses_sample_dim(self):
        # for (time, sample) data the median filter defaults to the 'sample' dim
        ds = make_burst([[1, 1, 1, 50, 1, 1, 1], [1, 1, 1, 1, 1, 99, 1]])
        ds.attrs["v_med_diff"] = 5
        result = qaqc.trim_med_diff(ds, "v")
        expected_nan = np.array(
            [
                [False, False, False, True, False, False, False],
                [False, False, False, False, False, True, False],
            ]
        )
        np.testing.assert_array_equal(np.isnan(result["v"].values), expected_nan)

    def test_noop_without_attr(self):
        ds = make_ts([1, 1, 50, 1])
        result = qaqc.trim_med_diff(ds, "v")
        np.testing.assert_array_equal(
            result["v"].values, np.array([1.0, 1.0, 50.0, 1.0])
        )
        assert "note" not in result["v"].attrs

    def test_malformed_kernel_size_warns_and_skips(self):
        # A 3-element kernel_size is invalid, so skip trimming
        ds = make_ts([1, 1, 1, 50, 1, 1, 1])
        ds.attrs["v_med_diff"] = 5
        ds.attrs["kernel_size"] = ["time", 3, 9]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = qaqc.trim_med_diff(ds, "v")
        assert any("kernel_size" in str(w.message) for w in caught)
        np.testing.assert_array_equal(
            result["v"].values, np.array([1.0, 1.0, 1.0, 50.0, 1.0, 1.0, 1.0])
        )
        assert "note" not in result["v"].attrs

    def test_malformed_2element_kernel_size_warns_and_skips(self):
        # A 2-element kernel_size with an unrecognized dim is invalid
        ds = make_ts([1, 1, 1, 50, 1, 1, 1])
        ds.attrs["v_med_diff"] = 5
        ds.attrs["kernel_size"] = ["not_a_dim", 3]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = qaqc.trim_med_diff(ds, "v")
        assert any("kernel_size" in str(w.message) for w in caught)
        np.testing.assert_array_equal(
            result["v"].values, np.array([1.0, 1.0, 1.0, 50.0, 1.0, 1.0, 1.0])
        )
        assert "note" not in result["v"].attrs


class TestTrimBadEns:
    def test_bad_ens_indiv_integer_index(self):
        ds = make_ts([1, 2, 3, 4, 5])
        ds.attrs["v_bad_ens_indiv"] = [2]
        result = qaqc.trim_bad_ens_indiv(ds, "v")
        expected = np.array([1.0, 2.0, np.nan, 4.0, 5.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    # FIXME: This is an inconcistency. Integers trim exclusive range while times trim inclusively
    def test_bad_ens_integer_range(self):
        # bad_ens with integer indices uses [start, stop) ranges (stop
        # exclusive) and NaNs the values in that range.
        ds = make_ts([1, 2, 3, 4, 5])
        ds.attrs["v_bad_ens"] = [1, 3]
        result = qaqc.trim_bad_ens(ds, "v")
        expected = np.array([1.0, np.nan, np.nan, 4.0, 5.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_bad_ens_datetime_range(self):
        # the datetime-string path masks by time inclusively
        ds = make_ts([1, 2, 3, 4, 5])
        ds.attrs["v_bad_ens"] = ["2020-01-01 00:01", "2020-01-01 00:02"]
        result = qaqc.trim_bad_ens(ds, "v")
        expected = np.array([1.0, np.nan, np.nan, 4.0, 5.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_bad_ens_indiv_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        result = qaqc.trim_bad_ens_indiv(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 3.0]))
        assert "note" not in result["v"].attrs


class TestTrimMask:
    def test_trim_mask_uses_other_var(self):
        # values are kept where the mask variable is not-null, NaN'd otherwise
        ds = make_ts([1, 2, 3, 4])
        ds["mvar"] = xr.DataArray([1.0, np.nan, 3.0, np.nan], dims="time")
        ds.attrs["v_mask"] = "mvar"
        result = qaqc.trim_mask(ds, "v")
        expected = np.array([1.0, np.nan, 3.0, np.nan])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_mask_expr_less_than(self):
        # mask/NaN 'v' wherever the expression P < 0.1 is true
        ds = make_ts([1, 2, 3, 4])
        ds["P"] = xr.DataArray([0.0, 0.2, 0.05, 0.3], dims="time")
        ds.attrs["v_mask_expr"] = "P < 0.1"
        result = qaqc.trim_mask_expr(ds, "v")
        expected = np.array([np.nan, 2.0, np.nan, 4.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_mask_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        ds["mvar"] = xr.DataArray([np.nan, np.nan, np.nan], dims="time")
        result = qaqc.trim_mask(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 3.0]))
        assert "note" not in result["v"].attrs


class TestTrimWarmup:
    def test_trim_warmup_removes_leading_samples(self):
        ds = xr.Dataset()
        ds["sample"] = xr.DataArray(np.arange(5), dims="sample")
        ds["v"] = xr.DataArray(np.arange(5, 10, dtype=float), dims="sample")
        ds.attrs["v_warmup_samples"] = 2
        result = qaqc.trim_warmup(ds, "v")
        # keeps samples where sample index > 2
        expected = np.array([np.nan, np.nan, np.nan, 8.0, 9.0])
        np.testing.assert_array_equal(result["v"].values, expected)
        assert "note" in result["v"].attrs

    def test_trim_warmup_requires_sample_coord(self):
        ds = make_ts([1, 2, 3])
        ds.attrs["v_warmup_samples"] = 1
        with pytest.raises(ValueError):
            qaqc.trim_warmup(ds, "v")

    def test_trim_warmup_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        result = qaqc.trim_warmup(ds, "v")
        np.testing.assert_array_equal(result["v"].values, np.array([1.0, 2.0, 3.0]))


class TestDropVars:
    def test_drop_vars_removes_listed_var(self):
        ds = make_ts([1, 2, 3])
        ds["extra"] = xr.DataArray([1.0, 2.0, 3.0], dims="time")
        ds.attrs["drop_vars"] = "extra"
        result = qaqc.drop_vars(ds)
        assert "extra" not in result
        assert "v" in result

    def test_drop_vars_warns_on_missing(self):
        ds = make_ts([1, 2, 3])
        ds.attrs["drop_vars"] = "does_not_exist"
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = qaqc.drop_vars(ds)
        assert any("cannot drop" in str(w.message) for w in caught)
        assert "v" in result

    def test_drop_vars_noop_without_attr(self):
        ds = make_ts([1, 2, 3])
        result = qaqc.drop_vars(ds)
        assert "v" in result
