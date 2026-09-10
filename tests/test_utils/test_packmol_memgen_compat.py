"""Check native sterol recognition and PDB round trips at the serial boundary."""

import importlib.util
from pathlib import Path

import pytest


@pytest.fixture
def compatibility():
    source = (
        Path(__file__).resolve().parents[2]
        / "src/mdtbx/_compat/packmol_memgen/sitecustomize.py"
    )
    spec = importlib.util.spec_from_file_location("memgen_compat_test", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pdb_fields_remain_aligned_across_hexadecimal_serials(compatibility, tmp_path):
    path = tmp_path / "serials.pdb"
    molecules = {
        (1, "A"): {
            ("ALA", 1, "CA", 99999, 1): (1.125, -2.5, 3.875),
            ("ALA", 1, "C", 100000, 2): (2.125, -2.5, 3.875),
            ("ALA", 1, "O", 100001, 3): (3.125, -2.5, 3.875),
        }
    }
    compatibility._write_ter_pdb(molecules, str(path))
    lines = path.read_text().splitlines()
    assert [line[6:11] for line in lines[:3]] == ["99999", "186a0", "186a1"]
    for line in lines[:3]:
        assert line[17:20] == "ALA" and line[21] == "A"
        assert float(line[38:46]) == -2.5 and float(line[46:54]) == 3.875
    assert lines[-2:] == ["TER", "END"]


def test_native_parser_recognizes_amber_cholesterol(compatibility, tmp_path):
    utils = pytest.importorskip("packmol_memgen.lib.utils")
    path = tmp_path / "sterol.pdb"
    compatibility._write_ter_pdb(
        {(1, ""): {("CHL", 1, "C1", 100000, 1): (0.0, 0.0, 0.0)}}, str(path)
    )
    recognized = utils.pdb_parse_TER(str(path), onlybb=False, filter_res=utils.sterols)
    assert len(recognized) == 1
    assert next(iter(next(iter(recognized.values()))))[3] == 100000


@pytest.mark.parametrize("headgroup_crossing", (False, True))
def test_sterol_check_includes_headgroups_and_whole_lipids(
    compatibility, tmp_path, headgroup_crossing
):
    utils = pytest.importorskip("packmol_memgen.lib.utils")
    import numpy as np

    path = tmp_path / "headgroup.pdb"
    ring_names = sorted({name for ring in utils.sterol_ring_probes for name in ring})
    sterol = {
        ("CHL", 1, name, index + 1, index + 1): (
            1.4 * np.cos(index * 2 * np.pi / len(ring_names)),
            1.4 * np.sin(index * 2 * np.pi / len(ring_names)),
            0.0,
        )
        for index, name in enumerate(ring_names)
    }
    offset = 0.0 if headgroup_crossing else 10.0
    lipid = {
        ("PC", 2, "C1", 50, 50): (offset, 0.0, -0.7),
        ("PC", 2, "C2", 51, 51): (offset, 0.0, 0.7),
        ("PA", 3, "C11", 52, 52): (20.0, 0.0, 0.0),
        ("PA", 3, "C12", 53, 53): (21.5, 0.0, 0.0),
    }
    compatibility._write_ter_pdb({(1, "A"): sterol, (2, "A"): lipid}, str(path))
    selected = utils.find_piercing_lipids(str(path))
    assert selected == ({(2, "A")} if headgroup_crossing else set())
    if selected:
        output = tmp_path / "clean.pdb"
        utils.remove_piercing_lipids(str(path), selected, outfile=str(output))
        retained = utils.pdb_parse_TER(str(output), onlybb=False)
        assert len(retained) == 1
        assert all(atom[0] == "CHL" for atoms in retained.values() for atom in atoms)


def test_sterol_check_handles_more_than_fifty_heavy_bonds(compatibility, tmp_path):
    utils = pytest.importorskip("packmol_memgen.lib.utils")
    path = tmp_path / "large-lipid.pdb"
    atoms = {("PA", 1, f"C{i}", i + 1, i + 1): (1.5 * i, 0.0, 0.0) for i in range(64)}
    compatibility._write_ter_pdb({(1, "A"): atoms}, str(path))
    assert utils.find_piercing_lipids(str(path)) == set()


@pytest.mark.parametrize("crossing", (False, True))
def test_lipid_removal_requires_crossing_a_nonsterol_ring(
    compatibility, tmp_path, crossing
):
    utils = pytest.importorskip("packmol_memgen.lib.utils")
    import numpy as np

    path = tmp_path / "protein-ring.pdb"
    names = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
    ring = {
        ("PHE", 1, name, index + 1, index + 1): (
            1.4 * np.cos(index * np.pi / 3),
            1.4 * np.sin(index * np.pi / 3),
            0.0,
        )
        for index, name in enumerate(names)
    }
    positions = (
        ((0.0, 0.0, -0.75), (0.0, 0.0, 0.75))
        if crossing
        else ((-0.75, 0.0, 1.0), (0.75, 0.0, 1.0))
    )
    lipid = {
        ("PA", 2, "C11", 7, 7): positions[0],
        ("PA", 2, "C12", 8, 8): positions[1],
    }
    compatibility._write_ter_pdb({(1, "A"): ring, (2, "A"): lipid}, str(path))
    assert utils.find_piercing_lipids(str(path)) == ({(2, "A")} if crossing else set())


def test_small_ring_search_excludes_large_and_chorded_cycles(compatibility):
    import numpy as np

    hexagon = np.array(
        [
            (1.4 * np.cos(i * np.pi / 3), 1.4 * np.sin(i * np.pi / 3), 0.0)
            for i in range(6)
        ]
    )
    assert len(compatibility._small_rings(hexagon)) == 1
    large = np.array(
        [
            (3.0 * np.cos(i * np.pi / 6), 3.0 * np.sin(i * np.pi / 6), 0.0)
            for i in range(12)
        ]
    )
    assert not compatibility._small_rings(large)
    square = np.array(
        [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)]
    )
    assert all(len(ring) == 3 for ring in compatibility._small_rings(square))
