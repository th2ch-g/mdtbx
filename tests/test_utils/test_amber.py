import pytest

from mdtbx.utils.amber import normalize_mol2_charges

METHANE = """@<TRIPOS>MOLECULE
LIG
@<TRIPOS>ATOM
      1 C1  0.0 0.0 0.0 c3 1 LIG -0.108800
      2 H1  0.0 0.0 1.0 hc 1 LIG 0.026700
      3 H2  0.0 1.0 0.0 hc 1 LIG 0.026700
      4 H3  1.0 0.0 0.0 hc 1 LIG 0.026700
      5 H4 -1.0 0.0 0.0 hc 1 LIG 0.026700
@<TRIPOS>BOND
"""


def test_rounding_residual_is_spread_evenly(tmp_path):
    mol2 = tmp_path / "LIG.mol2"
    mol2.write_text(METHANE)

    assert normalize_mol2_charges(mol2, 0) == pytest.approx(0.002)

    charges = [line.split()[8] for line in mol2.read_text().splitlines()[3:8]]
    assert charges == ["-0.108400"] + ["0.027100"] * 4


def test_wrong_total_charge_is_rejected(tmp_path):
    mol2 = tmp_path / "LIG.mol2"
    mol2.write_text(METHANE)

    with pytest.raises(RuntimeError, match="expected 1"):
        normalize_mol2_charges(mol2, 1)
    assert mol2.read_text() == METHANE
