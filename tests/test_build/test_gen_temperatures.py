"""
gen_temperatures unit tests

Tests the pure computation helper (calc_mu) and the validation logic (run).
"""

import math
import types

import pytest

from mdtbx.build.gen_temperatures import (
    A0,
    A1,
    B0,
    B1,
    calc_mu,
    exchange_statistics,
    run,
)


class TestCalcMu:
    def test_known_value(self):
        """calc_mu matches a hand calculation"""
        nw, np_val, temp, fener = 100, 50, 300.0, 0.0
        expected = (A0 + A1 * temp) * nw + (B0 + B1 * temp) * np_val - temp * fener
        assert calc_mu(nw, np_val, temp, fener) == pytest.approx(expected)

    def test_zero_system(self):
        """Returns 0 for nw=0 and np=0"""
        result = calc_mu(0, 0, 300.0, 0.0)
        assert result == 0.0

    def test_temperature_effect(self):
        """calc_mu changes with temperature (not monotonically, but it changes)"""
        mu1 = calc_mu(1000, 500, 300.0, 0.0)
        mu2 = calc_mu(1000, 500, 400.0, 0.0)
        assert mu1 != mu2


class TestGenTemperaturesRun:
    def _base_args(self, **kwargs):
        defaults = dict(
            pdes=0.2,
            tlow=300.0,
            thigh=350.0,
            nw=1000,
            np=500,
            tol=1e-3,
            pc=0,
            wc=3,
            hff=0,
            vs=0,
            alg=0,
        )
        defaults.update(kwargs)
        return types.SimpleNamespace(**defaults)

    def test_generates_temperature_ladder(self, capsys):
        """Valid input produces a temperature ladder"""
        args = self._base_args()
        run(args)
        captured = capsys.readouterr()
        assert "Temperature" in captured.out
        assert "300.00" in captured.out

    def test_first_temp_equals_tlow(self, capsys):
        """The first temperature equals tlow"""
        args = self._base_args(tlow=310.0, thigh=360.0)
        run(args)
        captured = capsys.readouterr()
        assert "310.00" in captured.out

    def test_invalid_pdes_raises(self):
        """A pdes outside 0-1 raises ValueError"""
        args = self._base_args(pdes=1.5)
        with pytest.raises(ValueError, match="Pdes"):
            run(args)

    @pytest.mark.parametrize("pdes", [0.0, 1.0])
    def test_pdes_endpoints_raise(self, pdes):
        with pytest.raises(ValueError, match="Pdes"):
            run(self._base_args(pdes=pdes))

    def test_thigh_must_be_greater_than_tlow(self):
        """thigh <= tlow raises ValueError"""
        args = self._base_args(tlow=350.0, thigh=300.0)
        with pytest.raises(ValueError):
            run(args)

    def test_tlow_must_be_positive(self):
        """tlow <= 0 raises ValueError"""
        args = self._base_args(tlow=0.0)
        with pytest.raises(ValueError):
            run(args)

    def test_zero_protein_atoms_raises(self):
        """np=0 raises ValueError"""
        args = self._base_args(np=0)
        with pytest.raises(ValueError, match="protein atoms"):
            run(args)

    def test_negative_water_count_raises(self):
        with pytest.raises(ValueError, match="water molecules"):
            run(self._base_args(nw=-1))

    def test_non_positive_tolerance_raises(self):
        with pytest.raises(ValueError, match="Tolerance"):
            run(self._base_args(tol=0.0))

    def test_nvt_not_supported(self):
        """alg=1 (NVT) is unsupported and raises ValueError"""
        args = self._base_args(alg=1)
        with pytest.raises(ValueError, match="constant volume"):
            run(args)

    def test_every_interval_reaches_the_requested_probability(self):
        result = run(self._base_args(thigh=400.0, tol=1e-6))

        temperatures = result["temperatures_k"]
        *inner, last = result["exchange_probabilities"]
        assert temperatures == sorted(temperatures)
        assert temperatures[-1] == 400.0
        assert inner == pytest.approx([0.2] * len(inner), abs=2e-6)
        assert last >= 0.2 - 1e-6


def test_exchange_probability_matches_numerical_integration():
    from scipy.integrate import quad

    values = dict(nw=3000, nprot=1000, ndf=20000, flex_ener=30.0)
    mu12, sigma, probability = exchange_statistics(300.0, 303.0, **values)
    beta = (1 / 300.0 - 1 / 303.0) / 0.008314

    def density(u):
        exponent = -beta * max(u, 0.0) - (u - mu12) ** 2 / (2 * sigma**2)
        return math.exp(exponent) / (sigma * math.sqrt(2 * math.pi))

    expected = sum(
        quad(density, low, high)[0]
        for low, high in [(mu12 - 12 * sigma, 0.0), (0.0, mu12 + 12 * sigma)]
    )
    assert probability == pytest.approx(expected, rel=1e-6)
