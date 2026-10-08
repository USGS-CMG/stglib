import unittest

import numpy as np
import pandas as pd
import xarray as xr

import stglib


class TestUtils(unittest.TestCase):
    def test_rotate(self):
        expected = (-np.sqrt(2) / 2, np.sqrt(2) / 2)
        result = stglib.aqd.aqdutils.rotate(0, 1, -45)
        np.testing.assert_almost_equal(expected, result)

        expected = (np.sqrt(2) / 2, np.sqrt(2) / 2)
        result = stglib.aqd.aqdutils.rotate(0, 1, 45)
        np.testing.assert_almost_equal(expected, result)
        print(expected, result)

        expected = (1, 0)
        result = stglib.aqd.aqdutils.rotate(0, 1, 90)
        np.testing.assert_almost_equal(expected, result)

        expected = (np.sqrt(2) / 2, -np.sqrt(2) / 2)
        result = stglib.aqd.aqdutils.rotate(0, 1, 135)
        np.testing.assert_almost_equal(expected, result)

        expected = (0, -1)
        result = stglib.aqd.aqdutils.rotate(0, 1, 180)
        np.testing.assert_almost_equal(expected, result)

        expected = (-1, 0)
        result = stglib.aqd.aqdutils.rotate(0, 1, 270)
        np.testing.assert_almost_equal(expected, result)

    def test_spcon_salinity(self):
        # Test the the roundtrip conversion results in the same as the input value.
        # This is an simplified conversion so we relax the relative tolerance.

        spcon = np.array([10000, 20000])
        salinity = np.array([5.63, 11.92])

        expected = salinity
        result = stglib.utils.salinity_from_spcon(spcon)
        np.testing.assert_allclose(expected, result, rtol=1e-3)

        expected = spcon
        result = stglib.utils.spcon_from_salinity(salinity)
        np.testing.assert_allclose(expected, result, rtol=1e-3)

        expected = spcon
        result = stglib.utils.spcon_from_salinity(
            stglib.utils.salinity_from_spcon(spcon)
        )
        np.testing.assert_allclose(expected, result, rtol=1e-3)


class TestClip(unittest.TestCase):
    def setUp(self):
        self.ds = xr.Dataset()
        self.ds["time"] = xr.DataArray(
            pd.date_range("2000-01-01 00:00", "2000-01-30 00:00", freq="15min"),
            dims="time",
        )
        self.ds.attrs["Deployment_date"] = "2000-01-01 00:05"
        self.ds.attrs["Recovery_date"] = "2000-01-29 23:00"

    def test_clip(self):
        expected = xr.Dataset()
        expected["time"] = xr.DataArray(
            pd.date_range("2000-01-01 00:15", "2000-01-29 23:00", freq="15min"),
            dims="time",
        )
        result = stglib.utils.clip_ds(self.ds)

        np.testing.assert_array_equal(expected["time"], result["time"])

    def test_clip_good_dates(self):
        expected = xr.Dataset()
        expected["time"] = xr.DataArray(
            pd.date_range("2000-01-10 15:45", "2000-01-19 00:00", freq="15min"),
            dims="time",
        )
        self.ds.attrs["good_dates"] = ["2000-01-10 15:41", "2000-01-19 00:00"]
        result = stglib.utils.clip_ds(self.ds)

        np.testing.assert_array_equal(expected["time"], result["time"])

    def test_clip_multiple_good_dates(self):
        expected = xr.Dataset()
        expected["time"] = xr.DataArray(
            np.hstack(
                [
                    pd.date_range("2000-01-10 15:45", "2000-01-19 00:00", freq="15min"),
                    pd.date_range("2000-01-21 15:45", "2000-01-23 00:00", freq="15min"),
                ]
            ),
            dims="time",
        )
        self.ds.attrs["good_dates"] = [
            "2000-01-10 15:41",
            "2000-01-19 00:00",
            "2000-01-21 15:41",
            "2000-01-23 00:00",
        ]
        result = stglib.utils.clip_ds(self.ds)

        np.testing.assert_array_equal(expected["time"], result["time"])

    def test_clip_good_ens(self):
        expected = xr.Dataset()
        expected["time"] = xr.DataArray(
            pd.date_range("2000-01-01 00:15", "2000-01-01 00:30", freq="15min"),
            dims="time",
        )
        self.ds.attrs["good_ens"] = [1, 3]
        result = stglib.utils.clip_ds(self.ds)

        np.testing.assert_array_equal(expected["time"], result["time"])


class TestClock(unittest.TestCase):
    def setUp(self):
        self.ds = xr.Dataset()
        self.ds["time"] = xr.DataArray(
            pd.date_range("2000-01-01 00:00", "2000-01-30 00:00", freq="15min"),
            dims="time",
        )
        self.ds.attrs["AQDAverageInterval"] = 120

    def test_clock_shift(self):
        origtime = self.ds["time"]
        result = stglib.utils.shift_time(
            self.ds, self.ds.attrs["AQDAverageInterval"] / 2
        )
        np.testing.assert_array_equal(
            result["time"],
            origtime
            + np.timedelta64(int(self.ds.attrs["AQDAverageInterval"] / 2), "s"),
        )

    def test_clock_error(self):
        origtime = self.ds["time"]
        self.ds.attrs["ClockError"] = 10
        result = stglib.utils.shift_time(self.ds, 0)
        np.testing.assert_array_equal(
            result["time"], origtime - np.timedelta64(self.ds.attrs["ClockError"], "s")
        )

    def test_clock_drift(self):
        origtime = self.ds["time"]
        self.ds.attrs["ClockDrift"] = 30
        result = stglib.utils.shift_time(self.ds, 0)
        assert result["time"][0] == origtime[0]
        assert result["time"][-1] == origtime[-1] - np.timedelta64(
            self.ds.attrs["ClockDrift"], "s"
        )


class TestSpeedDirection:
    def test_spd2uv_east(self):
        u, v = stglib.utils.spd2uv(1.0, 90.0)
        np.testing.assert_allclose(u, 1.0)
        np.testing.assert_allclose(v, 0.0, atol=1e-12)

    def test_spd2uv_north(self):
        u, v = stglib.utils.spd2uv(1.0, 0.0)
        np.testing.assert_allclose(u, 0.0, atol=1e-12)
        np.testing.assert_allclose(v, 1.0)

    def test_uv2spd_east(self):
        speed, heading = stglib.utils.uv2spd(1.0, 0.0)
        np.testing.assert_allclose(speed, 1.0)
        np.testing.assert_allclose(heading, 90.0)

    def test_uv2spd_north(self):
        speed, heading = stglib.utils.uv2spd(0.0, 1.0)
        np.testing.assert_allclose(speed, 1.0)
        np.testing.assert_allclose(heading, 0.0)

    def test_spd_uv_roundtrip(self):
        speed = np.array([0.5, 1.0, 2.5])
        heading = np.array([15.0, 130.0, 300.0])
        u, v = stglib.utils.spd2uv(speed, heading)
        speed2, heading2 = stglib.utils.uv2spd(u, v)
        np.testing.assert_allclose(speed2, speed)
        np.testing.assert_allclose(heading2, heading)


class TestCartPol:
    def test_cart2pol_known_point(self):
        rho, phi = stglib.utils.cart2pol(1.0, 1.0)
        np.testing.assert_allclose(rho, np.sqrt(2.0))
        np.testing.assert_allclose(phi, np.pi / 4)

    def test_pol2cart_known_point(self):
        x, y = stglib.utils.pol2cart(1.0, np.pi / 2)
        np.testing.assert_allclose(x, 0.0, atol=1e-12)
        np.testing.assert_allclose(y, 1.0)

    def test_cart_pol_roundtrip(self):
        x = np.array([1.0, -2.0, 3.0, 0.0])
        y = np.array([2.0, 1.0, -1.0, 4.0])
        rho, phi = stglib.utils.cart2pol(x, y)
        x2, y2 = stglib.utils.pol2cart(rho, phi)
        np.testing.assert_allclose(x2, x, atol=1e-12)
        np.testing.assert_allclose(y2, y, atol=1e-12)
