import numpy as np
import pytest
import xarray as xr

from stglib.core import utils, waves

g = 9.81


class TestWaveStats:
    def test_make_Hs(self):
        # Hs = 4 * sqrt(m0)
        assert waves.make_Hs(1.0) == 4.0
        assert waves.make_Hs(0.0) == 0.0
        np.testing.assert_allclose(waves.make_Hs(0.25), 2.0)
        np.testing.assert_allclose(
            waves.make_Hs(np.array([1.0, 4.0])), np.array([4.0, 8.0])
        )

    def test_make_Tm(self):
        # Tm = sqrt(m0 / m2)
        np.testing.assert_allclose(waves.make_Tm(4.0, 1.0), 2.0)
        np.testing.assert_allclose(waves.make_Tm(1.0, 4.0), 0.5)

    def test_make_moment_flat_spectrum(self):
        # For Pnn == 1 over [f0, f1], the 0th moment is the trapezoidal integral == f1 - f0
        f = np.linspace(0.1, 0.5, 101)
        Pnn = np.ones_like(f)
        np.testing.assert_allclose(waves.make_moment(f, Pnn, 0), 0.4)

    def test_make_moment_first_moment(self):
        # m1 of a flat unit spectrum over [f0, f1] is (f1^2 - f0^2) / 2
        f = np.linspace(0.0, 1.0, 1001)
        Pnn = np.ones_like(f)
        np.testing.assert_allclose(waves.make_moment(f, Pnn, 1), 0.5, rtol=1e-6)

    def test_make_Tp(self):
        f = np.array([0.1, 0.2, 0.3, 0.4])
        Pnn = xr.DataArray(
            [1.0, 5.0, 2.0, 1.0], dims="frequency", coords={"frequency": f}
        )
        np.testing.assert_allclose(waves.make_Tp(Pnn), 1.0 / 0.2)

    def test_make_Tp_peak_at_zeroth_frequency_is_nan(self):
        f = np.array([0.1, 0.2, 0.3, 0.4])
        Pnn = xr.DataArray(
            [9.0, 1.0, 1.0, 1.0], dims="frequency", coords={"frequency": f}
        )
        assert np.isnan(waves.make_Tp(Pnn))

    def test_elevation_spectra(self):
        # Snn = Pxx / Kp**2
        Pxx = np.array([4.0, 9.0])
        Kp = np.array([2.0, 3.0])
        np.testing.assert_allclose(
            waves.elevation_spectra(Pxx, Kp), np.array([1.0, 1.0])
        )

    def test_transfer_function_at_surface(self):
        # At z == h (sensor at surface) Kp == 1 for any k
        k = np.array([0.5, 1.0])
        h = 10.0
        z = 10.0
        np.testing.assert_allclose(waves.transfer_function(k, h, z), np.ones(2))

    def test_transfer_function_decays_with_depth(self):
        # For a sensor below the surface (z < h), Kp < 1 and decreases with k
        k = np.array([0.1, 0.5, 1.0])
        h = 10.0
        z = 2.0
        Kp = waves.transfer_function(k, h, z)
        assert np.all(Kp < 1.0)
        assert np.all(np.diff(Kp) < 0)  # monotonically decreasing with k


class TestQkfs:
    def test_deep_water_limit(self):
        # In deep water (kh >> 1), k = omega^2 / g
        omega = np.array([2 * np.pi / 2.0])  # T = 2 s
        h = 1000.0
        k = waves.qkfs(omega, h)
        np.testing.assert_allclose(k, omega**2 / g, rtol=1e-3)

    def test_shallow_water_limit(self):
        # In shallow water (kh << 1), k = omega / sqrt(g*h)
        omega = np.array([2 * np.pi / 100.0])  # long period
        h = 2.0
        k = waves.qkfs(omega, h)
        np.testing.assert_allclose(k, omega / np.sqrt(g * h), rtol=1e-3)

    def test_returns_positive_wavenumber(self):
        omega = np.array([0.5, 1.0, 2.0])
        k = waves.qkfs(omega, 5.0)
        assert np.all(k > 0)


class TestPowerOfTwo:
    @pytest.mark.parametrize(
        "x,expected",
        [(0, 1), (1, 1), (2, 2), (3, 4), (5, 8), (8, 8), (1000, 1024)],
    )
    def test_next_power_of_2(self, x, expected):
        assert waves.next_power_of_2(x) == expected

    @pytest.mark.parametrize(
        "x,expected",
        [(1, 1), (2, 2), (3, 2), (5, 4), (8, 8), (1000, 512)],
    )
    def test_floor_power_of_2(self, x, expected):
        assert waves.floor_power_of_2(x) == expected


class TestDirectionConventions:
    def test_polar2compass_cardinals(self):
        polar = np.array([0.0, 90.0, 180.0, 270.0])
        expected = np.array([90.0, 0.0, 270.0, 180.0])
        np.testing.assert_allclose(waves.polar2compass(polar), expected)

    def test_polar2compass_wraps_positive(self):
        comp = waves.polar2compass(np.array([135.0, 200.0, 350.0]))
        assert np.all(comp >= 0)
        assert np.all(comp < 360)

    def test_to2from_cardinals(self):
        todir = np.array([0.0, 90.0, 180.0, 270.0])
        expected = np.array([180.0, 270.0, 0.0, 90.0])
        np.testing.assert_allclose(waves.to2from(todir), expected)

    def test_to2from_roundtrip(self):
        todir = np.array([10.0, 95.0, 200.0, 355.0])
        np.testing.assert_allclose(waves.to2from(waves.to2from(todir)), todir)
