import subprocess
import sys

from mdtbx.build.find_bond import _select_bonds, _tleap_residue_numbers


def test_tleap_residue_numbers_are_sequential_across_chains():
    records = [
        (1, "", "A", "10"),
        (2, "", "A", "10"),
        (3, "", "A", "11"),
        (4, "", "B", "10"),
        (5, "", "B", "10"),
    ]

    assert _tleap_residue_numbers(records) == {
        1: 1,
        2: 1,
        3: 2,
        4: 3,
        5: 3,
    }


def test_tleap_residue_numbers_follow_atom_order_not_pdb_number():
    records = [(4, "", "B", "1"), (1, "", "A", "100"), (2, "", "A", "100")]

    assert _tleap_residue_numbers(records) == {1: 1, 2: 1, 4: 2}


def test_disulfides_become_cyx_without_thiol_hydrogens(tmp_path):
    def cys(serial, resid, chain, x, sg_x):
        atoms = [("CA", x, 0.0, "C"), ("SG", sg_x, 0.0, "S"), ("HG", x, 1.3, "H")]
        return [
            f"ATOM  {serial + i:5d}  {name:<3} CYS {chain}{resid:4d}    "
            f"{ax:8.3f}{y:8.3f}{0.0:8.3f}  1.00  0.00          {element:>2}"
            for i, (name, ax, y, element) in enumerate(atoms)
        ]

    lines = cys(1, 1, "A", 0.0, 1.8) + cys(4, 1, "B", 5.6, 3.8)
    lines += cys(7, 9, "C", 40.0, 41.8)
    (tmp_path / "in.pdb").write_text("\n".join([*lines, "END"]) + "\n")

    subprocess.run(
        [sys.executable, "-m", "mdtbx", "find_bond", "-s", "in.pdb"]
        + ["-o", "bond.txt", "-op", "out.pdb"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
    )

    atoms = [
        (line[21], line[17:20], line[12:16].strip())
        for line in (tmp_path / "out.pdb").read_text().splitlines()
        if line.startswith("ATOM")
    ]
    assert {resn for chain, resn, _ in atoms if chain in "AB"} == {"CYX"}
    assert not [a for a in atoms if a[0] in "AB" and a[2] == "HG"]
    assert ("C", "CYS", "HG") in atoms
    assert (tmp_path / "bond.txt").read_text() == "bond SYS.1.SG SYS.2.SG"


def test_bonds_prefer_the_shortest_distance_and_skip_one_residue():
    def atom(residue, x):
        return {"residue": residue, "resn": "CYS", "name": "SG", "xyz": (x, 0.0, 0.0)}

    atoms = {1: atom(1, 0.0), 2: atom(2, 2.9), 3: atom(3, 4.9), 4: atom(3, 5.1)}
    pairs = [(("m", a), ("m", b)) for a, b in [(1, 2), (2, 3), (2, 4), (3, 4)]]

    assert _select_bonds(pairs, atoms) == [(2, 3)]
