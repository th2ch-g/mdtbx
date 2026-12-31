"""Tests for ion counts."""

import pytest

from mdtbx.utils.ions import calc_ion_conc_from_volume


class TestCalcIonConcFromVolume:
    def test_known_value(self):
        """
        For volume=1e6 A^3 and concentration=0.15 M,
        ionnum = 1e6 * 0.15 * 6.022 // 10000 = 90
        """
        result = calc_ion_conc_from_volume(1e6, 0.15)
        assert result == 90

    def test_zero_concentration(self):
        result = calc_ion_conc_from_volume(1e6, 0.0)
        assert result == 0

    def test_returns_int(self):
        result = calc_ion_conc_from_volume(1e6, 0.15)
        assert isinstance(result, int)

    def test_proportional_to_volume(self):
        """Doubling the volume roughly doubles the ion count"""
        n1 = calc_ion_conc_from_volume(1e6, 0.15)
        n2 = calc_ion_conc_from_volume(2e6, 0.15)
        assert abs(n2 - 2 * n1) <= 1  # Allow for integer truncation

    def test_proportional_to_concentration(self):
        """Doubling the concentration roughly doubles the ion count"""
        n1 = calc_ion_conc_from_volume(1e6, 0.10)
        n2 = calc_ion_conc_from_volume(1e6, 0.20)
        assert abs(n2 - 2 * n1) <= 1

    @pytest.mark.parametrize(
        ("volume", "concentration"),
        [(-1.0, 0.15), (1e6, -0.15), (float("nan"), 0.15)],
    )
    def test_invalid_inputs_raise(self, volume, concentration):
        with pytest.raises(ValueError):
            calc_ion_conc_from_volume(volume, concentration)
