import pytest

from mdtbx.build.pdb_caps import normalize_methyl_hydrogen_names


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("ATOM      1 1HH3 ACE A   1\n", "ATOM      1  H1  ACE A   1\n"),
        ("ATOM      2 2HH3 NME A   2\n", "ATOM      2  H2  NME A   2\n"),
        ("ATOM      3 HH33 ACE A   1\n", "ATOM      3  H3  ACE A   1\n"),
    ],
)
def test_normalize_methyl_hydrogen_names(source, expected):
    assert normalize_methyl_hydrogen_names(source) == expected


def test_unrelated_atom_name_is_unchanged():
    line = "ATOM      1  CA  ALA A   1\n"

    assert normalize_methyl_hydrogen_names(line) == line


def test_capping_accepts_a_protonated_n_terminus(tmp_path):
    import subprocess
    import sys

    code = """
import pymol
from pymol import cmd
pymol.finish_launching(["pymol", "-cq"])
cmd.fab("AS", "target", hydro=1)
cmd.edit("first (name N)")
cmd.h_fill()
cmd.save("in.pdb", "target")
"""
    subprocess.run([sys.executable, "-c", code], cwd=tmp_path, check=True)
    for command, source, prefix in (
        ("addace", "in.pdb", "ace"),
        ("addnme", "ace.pdb", "capped"),
    ):
        subprocess.run(
            [sys.executable, "-m", "mdtbx", command, "-s", source, "-o", prefix],
            cwd=tmp_path,
            check=True,
            capture_output=True,
        )
    names = {
        (line[17:20], line[12:16].strip())
        for line in (tmp_path / "capped.pdb").read_text().splitlines()
        if line.startswith("ATOM") or line.startswith("HETATM")
    }
    assert {("ACE", "C"), ("ACE", "H1"), ("NME", "N"), ("NME", "C")} <= names
