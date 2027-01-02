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


def test_split_frcmod_keeps_primary_terms_and_reports_missing_ones(tmp_path):
    from mdtbx.utils.amber import split_frcmod

    zero = "0.00   0.000       ATTN, need revision"
    primary = tmp_path / "primary.frcmod"
    fallback = tmp_path / "fallback.frcmod"
    primary.write_text(
        f"Remark\nMASS\n\nBOND\nCT-N3   {zero}\nCT-NX   {zero}\n\n"
        f"IMPROPER\nCT-N3-C -O    {zero}\n"
    )
    fallback.write_text(
        "Remark\nMASS\n\nBOND\nN3-CT  300.00   1.470\nCT-CT  999.00   9.999\n"
        f"CT-NX   {zero}\nC -O    {zero}\n\nIMPROPER\nN3-O -C -CT    1.1  180.0  2.0\n"
    )

    assert split_frcmod(primary, fallback) == {
        "missing": ["BOND CT-NX"],
        "default": [],
    }
    assert "ATTN" not in primary.read_text() + fallback.read_text()
    text = fallback.read_text()
    assert "N3-CT" in text and "N3-O -C -CT" in text
    assert "CT-CT" not in text and "C -O " not in text


def test_split_frcmod_reports_terms_filled_with_a_default(tmp_path):
    from mdtbx.utils.amber import split_frcmod

    primary = tmp_path / "primary.frcmod"
    fallback = tmp_path / "fallback.frcmod"
    primary.write_text(
        "R\nIMPROPER\nCT-N -C -O    1.1  180.0  2.0   Using the default value\n"
    )
    fallback.write_text(
        "R\nIMPROPER\nCT-N -C -O    2.2  180.0  2.0   same as X -X -c -o\n"
    )

    terms = split_frcmod(primary, fallback)

    assert terms == {"missing": [], "default": ["IMPR C-CT-N-O"]}
    assert "1.1" in primary.read_text()
    assert "2.2" not in fallback.read_text()
