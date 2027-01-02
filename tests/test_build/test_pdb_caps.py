import pytest

from mdtbx.build.pdb_caps import normalize_methyl_hydrogen_names, repair_caps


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
        result = subprocess.run(
            [sys.executable, "-m", "mdtbx", command, "-s", source, "-o", prefix],
            cwd=tmp_path,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, result.stderr
    names = {
        (line[17:20], line[12:16].strip())
        for line in (tmp_path / "capped.pdb").read_text().splitlines()
        if line.startswith("ATOM") or line.startswith("HETATM")
    }
    assert {("ACE", "C"), ("ACE", "H1"), ("NME", "N"), ("NME", "C")} <= names

    subprocess.run(
        [
            sys.executable,
            "-m",
            "mdtbx",
            "find_bond",
            "-s",
            "capped.pdb",
            "-op",
            "prepared.pdb",
        ],
        cwd=tmp_path,
        check=True,
        capture_output=True,
    )
    (tmp_path / "test.in").write_text(
        "source leaprc.protein.ff14SB\np = loadpdb prepared.pdb\n"
        "saveamberparm p peptide.parm7 peptide.rst7\nquit\n"
    )
    subprocess.run(
        ["tleap", "-f", "test.in"], cwd=tmp_path, check=True, capture_output=True
    )
    import parmed

    peptide = parmed.load_file(str(tmp_path / "peptide.parm7"))
    assert [r.name for r in peptide.residues] == ["ACE", "ALA", "SER", "NME"]
    assert not any(a.name == "OXT" for a in peptide.atoms)
    assert {
        frozenset((b.atom1.residue.idx, b.atom2.residue.idx))
        for b in peptide.bonds
        if b.atom1.residue is not b.atom2.residue
    } == {frozenset((0, 1)), frozenset((1, 2)), frozenset((2, 3))}


def test_ter_records_separate_chains_but_not_caps(tmp_path):
    path = tmp_path / "capped.pdb"
    path.write_text(
        "ATOM      1  C   ACE A   0\nTER\nATOM      2  CA  ALA A   1\nTER\n"
        "ATOM      3  N   NME A   2\nATOM      4  CH3 NME A   2\n"
        "ATOM      5  C   ACE B   0\nATOM      6  CA  ALA B   1\nTER\nEND\n"
    )

    repair_caps(path)

    records = [line.split()[:4] for line in path.read_text().splitlines()]
    assert [r[0] if len(r) == 1 else r[3] for r in records] == [
        "ACE",
        "ALA",
        "NME",
        "NME",
        "TER",
        "ACE",
        "ALA",
        "TER",
        "END",
    ]
