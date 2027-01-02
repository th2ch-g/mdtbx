"""
parse_top (GromacsTopologyParser) unit tests

Tests the topology parser against tests/fixtures/sample.top.
"""

import pytest

from mdtbx.utils.parse_top import GromacsTopologyParser


@pytest.fixture(scope="module")
def parser(sample_top_path):
    return GromacsTopologyParser(str(sample_top_path))


class TestGromacsTopologyParser:
    def test_get_all_moleculetypes(self, parser):
        """Moleculetype names are read correctly"""
        moltypes = parser.get_all_moleculetypes()
        assert "Protein" in moltypes
        assert "SOL" in moltypes

    def test_moleculetype_order(self, parser):
        """The order of definition is preserved"""
        moltypes = parser.get_all_moleculetypes()
        assert moltypes.index("Protein") < moltypes.index("SOL")

    def test_get_atoms_in_protein(self, parser):
        """The atom list of Protein can be retrieved"""
        atoms = parser.get_atoms_in("Protein")
        assert len(atoms) > 0

    def test_protein_atom_fields(self, parser):
        """The atom dictionary holds the required fields"""
        atoms = parser.get_atoms_in("Protein")
        first = atoms[0]
        assert "atom_type" in first
        assert "index" in first
        assert "resid" in first
        assert "resname" in first
        assert "name" in first
        assert "moleculetype" in first

    def test_atoms_carry_their_moleculetype(self, parser):
        """Every atom carries the name of the moleculetype it belongs to"""
        assert {a["moleculetype"] for a in parser.get_atoms_in("Protein")} == {
            "Protein"
        }
        assert {a["moleculetype"] for a in parser.get_atoms_in("SOL")} == {"SOL"}

    def test_protein_residue_names(self, parser):
        """ALA and GLY residues are present (matching the fixture)"""
        atoms = parser.get_atoms_in("Protein")
        resnames = {a["resname"] for a in atoms}
        assert "ALA" in resnames
        assert "GLY" in resnames

    def test_get_atoms_in_sol(self, parser):
        """The atom list of SOL can be retrieved"""
        atoms = parser.get_atoms_in("SOL")
        assert len(atoms) == 3  # OW, HW1, HW2

    def test_sol_atom_names(self, parser):
        """The SOL atom names are correct"""
        atoms = parser.get_atoms_in("SOL")
        names = [a["name"] for a in atoms]
        assert "OW" in names
        assert "HW1" in names
        assert "HW2" in names

    def test_get_insert_linenumber(self, parser):
        """The insertion line number is returned as an int"""
        lineno = parser.get_insert_linenumber_in("Protein")
        assert isinstance(lineno, int)
        assert lineno > 0

    def test_atom_index_sequential(self, parser):
        """Atom indices are contiguous"""
        atoms = parser.get_atoms_in("Protein")
        indices = [a["index"] for a in atoms]
        assert indices == list(range(1, len(atoms) + 1))

    def test_invalid_moleculetype_raises(self, parser):
        """An unknown moleculetype name raises KeyError"""
        with pytest.raises(KeyError):
            parser.get_atoms_in("NONEXISTENT")

    def test_section_headers_allow_inline_comments(self, tmp_path):
        topology = tmp_path / "inline-comment.top"
        topology.write_text(
            "[ moleculetype ] ; molecule definition\n"
            "Protein 3\n"
            "[ atoms ] ; atom records\n"
            "1 CT 1 ALA CA 1 0.0 12.0 ; alpha carbon\n"
            "[ system ] ; system name\n"
            "Example\n"
        )

        parsed = GromacsTopologyParser(str(topology))

        assert parsed.get_all_moleculetypes() == ["Protein"]
        assert parsed.get_atoms_in("Protein")[0]["name"] == "CA"

    def test_empty_topology_is_supported(self, tmp_path):
        topology = tmp_path / "empty.top"
        topology.write_text("")

        parsed = GromacsTopologyParser(str(topology))

        assert parsed.get_all_moleculetypes() == []

    def test_section_names_are_case_insensitive(self, tmp_path):
        topology = tmp_path / "uppercase.top"
        topology.write_text(
            "[ MOLECULETYPE ]\nProtein 3\n[ ATOMS ]\n1 CT 1 ALA CA 1 0.0 12.0\n"
        )

        parsed = GromacsTopologyParser(str(topology))

        assert parsed.get_atoms_in("Protein")[0]["name"] == "CA"

    def test_duplicate_moleculetype_raises(self, tmp_path):
        topology = tmp_path / "duplicate.top"
        topology.write_text(
            "[ moleculetype ]\nProtein 3\n[ moleculetype ]\nProtein 3\n"
        )

        with pytest.raises(ValueError, match="Duplicate moleculetype"):
            GromacsTopologyParser(str(topology))

    def test_malformed_atom_record_reports_line(self, tmp_path):
        topology = tmp_path / "malformed.top"
        topology.write_text("[ moleculetype ]\nProtein 3\n[ atoms ]\n1 CT\n")

        with pytest.raises(ValueError, match=r"malformed\.top:4"):
            GromacsTopologyParser(str(topology))

    def test_atoms_without_moleculetype_raises(self, tmp_path):
        topology = tmp_path / "orphan-atoms.top"
        topology.write_text("[ atoms ]\n1 CT 1 ALA CA\n")

        with pytest.raises(ValueError, match="no preceding moleculetype"):
            GromacsTopologyParser(str(topology))

    def test_moleculetype_without_declaration_raises(self, tmp_path):
        topology = tmp_path / "missing-name.top"
        topology.write_text("[ moleculetype ]\n")

        with pytest.raises(ValueError, match="declaration is missing"):
            GromacsTopologyParser(str(topology))


CONDITIONAL_TOPOLOGY = """[ moleculetype ]
ION 1
[ atoms ]
#ifdef AMBER
1 IP 1 NA NA 1 1.0
#else
1 IB 1 NA NA 1 1.0
#endif

[ moleculetype ]
LIG 3
[ atoms ]
1 c3 1 LIG C1 1 0.1
2 oh 1 LIG O1 1 -0.1

[ system ]
test
[ molecules ]
ION 2
LIG 1
"""


def test_molecule_blocks_refuses_atoms_behind_a_define(tmp_path):
    from mdtbx.utils.parse_top import molecule_blocks

    topology = tmp_path / "conditional.top"
    topology.write_text(CONDITIONAL_TOPOLOGY)

    with pytest.raises(ValueError, match="grompp -pp"):
        molecule_blocks(topology)


def test_molecule_blocks_reports_types_and_charges(tmp_path):
    from mdtbx.utils.parse_top import molecule_blocks

    topology = tmp_path / "plain.top"
    topology.write_text(
        CONDITIONAL_TOPOLOGY.replace("#ifdef AMBER\n", "")
        .replace("#else\n1 IB 1 NA NA 1 1.0\n", "")
        .replace("#endif\n", "")
    )

    blocks = molecule_blocks(topology)

    assert [block.first_atom for block in blocks] == [1, 3]
    assert blocks[1].parameters == [("c3", 0.1), ("oh", -0.1)]


def test_molecule_blocks_accepts_parmed_water_branches(tmp_path):
    from mdtbx.utils.parse_top import molecule_blocks

    topology = tmp_path / "water.top"
    topology.write_text(
        "[ moleculetype ]\nWAT 3\n[ atoms ]\n"
        "1 OW 1 WAT O 1 -0.8\n2 HW 1 WAT H1 1 0.4\n3 HW 1 WAT H2 1 0.4\n"
        "#ifdef FLEXIBLE\n[ bonds ]\n1 2 1 0.1 1000\n"
        "#else\n[ settles ]\n1 1 0.09572 0.15136\n#endif\n"
        "[ moleculetype ]\nLIG 3\n[ atoms ]\n1 C 1 LIG C 1 0\n"
        "[ system ]\nwater\n[ molecules ]\nWAT 2\nLIG 1\n"
    )
    assert molecule_blocks(topology)[1].first_atom == 7
    valid = topology.read_text()
    for before, after in [
        ("WAT 2", "#ifdef SOLV\nWAT 2\n#endif"),
        ("WAT 2", '#include "unknown.itp"'),
        ("#ifdef FLEXIBLE", '#include "unknown.itp"\n#ifdef FLEXIBLE'),
        ("[ settles ]", "4 HW 1 WAT H3 1 0"),
    ]:
        topology.write_text(valid.replace(before, after))
        with pytest.raises(ValueError, match="grompp -pp"):
            molecule_blocks(topology)
