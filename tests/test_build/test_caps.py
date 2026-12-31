"""Cap real peptides in a real PyMOL process."""

import subprocess
import sys

import pytest

FAB = """
import sys
from pymol import cmd
cmd.fab(sys.argv[1], "p", chain="A", resi=5)
cmd.remove("hydro or name OXT")
cmd.save("raw.pdb", "p")
"""


def peptide(directory, sequence, reverse):
    subprocess.run([sys.executable, "-c", FAB, sequence], cwd=directory, check=True)
    lines = [
        line
        for line in (directory / "raw.pdb").read_text().splitlines()
        if line.startswith("ATOM")
    ]
    if reverse:
        lines.sort(key=lambda line: -int(line[22:26]))
    (directory / "in.pdb").write_text("\n".join(lines) + "\nEND\n")


def cap(directory, command, source, prefix):
    return subprocess.run(
        [sys.executable, "-m", "mdtbx", command, "-s", source, "-o", prefix],
        cwd=directory,
        capture_output=True,
        text=True,
    )


def residues(path):
    order = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            key = (int(line[22:26]), line[17:20])
            if key not in order:
                order.append(key)
    return sorted(order)


@pytest.mark.parametrize("reverse", [False, True])
def test_caps_go_on_the_chain_ends_for_any_atom_order(tmp_path, reverse):
    peptide(tmp_path, "GAS", reverse)
    result = cap(tmp_path, "addace", "in.pdb", "a")
    assert result.returncode == 0, result.stderr
    result = cap(tmp_path, "addnme", "a.pdb", "b")
    assert result.returncode == 0, result.stderr
    names = [name for _number, name in residues(tmp_path / "b.pdb")]
    assert names == ["ACE", "GLY", "ALA", "SER", "NME"]


def test_a_capped_chain_is_refused(tmp_path):
    peptide(tmp_path, "GAS", False)
    assert cap(tmp_path, "addace", "in.pdb", "a").returncode == 0
    result = cap(tmp_path, "addace", "a.pdb", "again")
    assert result.returncode == 2
    assert "already" in result.stderr
    assert not (tmp_path / "again.pdb").exists()
