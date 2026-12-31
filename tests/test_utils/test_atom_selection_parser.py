"""
atom_selection_parser unit tests

Tests the pure parsing logic of SelectionParser / AtomSelector. It depends
on no external tool and on no file I/O.
"""

import pytest

from mdtbx.utils.atom_selection_parser import (
    All,
    And,
    AtomSelector,
    Backbone,
    Bracket,
    Chain,
    Index,
    Moleculetype,
    Name,
    Not,
    Or,
    Protein,
    ResId,
    ResName,
    SelectionParser,
    Sidechain,
    Water,
    Ion,
    parse_selection,
)

# ---------------------------------------------------------------------------
# Helpers: atom dictionaries for the tests
# ---------------------------------------------------------------------------

ALA_CA = {"resname": "ALA", "name": "CA", "resid": 1, "index": 1}
ALA_CB = {"resname": "ALA", "name": "CB", "resid": 1, "index": 2}
GLY_N = {"resname": "GLY", "name": "N", "resid": 2, "index": 3}
HOH_O = {"resname": "HOH", "name": "O", "resid": 3, "index": 4}
NA_ION = {"resname": "NA", "name": "NA", "resid": 4, "index": 5}
PROTEIN_CA = {
    "resname": "ALA",
    "name": "CA",
    "resid": 1,
    "index": 1,
    "moleculetype": "Protein_chain_A",
}
SOL_OW = {
    "resname": "SOL",
    "name": "OW",
    "resid": 1,
    "index": 1,
    "moleculetype": "SOL",
}

# ---------------------------------------------------------------------------
# Basic SelectionNode evaluation
# ---------------------------------------------------------------------------


class TestAll:
    def test_always_true(self):
        node = All()
        assert node.eval(ALA_CA)
        assert node.eval(HOH_O)
        assert node.eval({})


class TestProtein:
    def test_ala_is_protein(self):
        assert Protein().eval(ALA_CA)

    def test_water_is_not_protein(self):
        assert not Protein().eval(HOH_O)

    def test_unknown_resname_is_not_protein(self):
        assert not Protein().eval({"resname": "LIG", "name": "C1"})

    @pytest.mark.parametrize("resname", ["HID", "HIE", "HIP", "CYM", "CYX"])
    def test_amber_protein_variants_are_protein(self, resname):
        assert Protein().eval({"resname": resname, "name": "CA"})


class TestWater:
    def test_hoh_is_water(self):
        assert Water().eval(HOH_O)

    def test_sol_is_water(self):
        assert Water().eval({"resname": "SOL", "name": "OW"})

    def test_protein_is_not_water(self):
        assert not Water().eval(ALA_CA)


class TestIon:
    @pytest.mark.parametrize("ion_name", ["Na+", "Cl-", "MG2+", "ZN2+"])
    def test_common_amber_ion_names(self, ion_name):
        assert Ion().eval({"resname": ion_name, "name": ion_name})

    def test_protein_alpha_carbon_is_not_calcium(self):
        assert not Ion().eval(ALA_CA)


class TestBackbone:
    def test_ca_is_backbone(self):
        assert Backbone().eval(ALA_CA)

    def test_cb_is_not_backbone(self):
        assert not Backbone().eval(ALA_CB)

    def test_n_is_backbone(self):
        assert Backbone().eval({"resname": "ALA", "name": "N"})

    def test_water_o_is_not_backbone(self):
        assert not Backbone().eval(HOH_O)


class TestSidechain:
    def test_cb_is_sidechain(self):
        assert Sidechain().eval(ALA_CB)

    def test_ca_is_not_sidechain(self):
        assert not Sidechain().eval(ALA_CA)

    def test_water_is_not_sidechain(self):
        assert not Sidechain().eval(HOH_O)


class TestResName:
    def test_match_single(self):
        assert ResName(["ALA"]).eval(ALA_CA)

    def test_match_multiple(self):
        assert ResName(["ALA", "GLY"]).eval(GLY_N)

    def test_no_match(self):
        assert not ResName(["ALA"]).eval(HOH_O)

    def test_wildcard(self):
        assert ResName(["A*"]).eval(ALA_CA)
        assert not ResName(["A*"]).eval(GLY_N)


class TestResId:
    def test_match(self):
        assert ResId([1]).eval(ALA_CA)

    def test_range(self):
        assert ResId([1, 2, 3]).eval(GLY_N)

    def test_no_match(self):
        assert not ResId([5, 6]).eval(ALA_CA)


class TestName:
    def test_match(self):
        assert Name(["CA"]).eval(ALA_CA)

    def test_wildcard_prefix(self):
        assert Name(["C*"]).eval(ALA_CA)
        assert Name(["C*"]).eval(ALA_CB)
        assert not Name(["C*"]).eval(GLY_N)

    def test_wildcard_all(self):
        assert Name(["*"]).eval(ALA_CA)


class TestIndex:
    def test_match(self):
        assert Index([1]).eval(ALA_CA)

    def test_no_match(self):
        assert not Index([99]).eval(ALA_CA)


class TestMoleculetype:
    def test_match(self):
        assert Moleculetype(["SOL"]).eval(SOL_OW)

    def test_no_match(self):
        assert not Moleculetype(["SOL"]).eval(PROTEIN_CA)

    def test_wildcard(self):
        assert Moleculetype(["Protein*"]).eval(PROTEIN_CA)

    def test_case_sensitive(self):
        assert not Moleculetype(["sol"]).eval(SOL_OW)

    def test_missing_key_is_false(self):
        assert not Moleculetype(["SOL"]).eval(ALA_CA)


class TestNot:
    def test_inverts_protein(self):
        assert Not(Protein()).eval(HOH_O)
        assert not Not(Protein()).eval(ALA_CA)


class TestAnd:
    def test_both_true(self):
        assert And([Protein(), Backbone()]).eval(ALA_CA)

    def test_one_false(self):
        assert not And([Protein(), Backbone()]).eval(ALA_CB)

    def test_empty_is_true(self):
        assert And([]).eval(ALA_CA)


class TestOr:
    def test_one_true(self):
        assert Or([Protein(), Water()]).eval(HOH_O)
        assert Or([Protein(), Water()]).eval(ALA_CA)

    def test_both_false(self):
        assert not Or([Protein(), Water()]).eval(NA_ION)

    def test_empty_is_false(self):
        assert not Or([]).eval(ALA_CA)


# ---------------------------------------------------------------------------
# SelectionParser parse results
# ---------------------------------------------------------------------------


class TestSelectionParser:
    def test_protein(self):
        result = SelectionParser("protein").parse()
        assert isinstance(result, Protein)

    def test_all(self):
        result = SelectionParser("all").parse()
        assert isinstance(result, All)

    def test_resname_single(self):
        result = SelectionParser("resname ALA").parse()
        assert isinstance(result, ResName)
        assert result.names == ["ALA"]

    def test_resname_multiple(self):
        result = SelectionParser("resname ALA GLY").parse()
        assert isinstance(result, ResName)
        assert result.names == ["ALA", "GLY"]

    def test_resid_single(self):
        result = SelectionParser("resid 5").parse()
        assert isinstance(result, ResId)
        assert result.ids == [5]

    def test_resid_range(self):
        result = SelectionParser("resid 1 to 5").parse()
        assert isinstance(result, ResId)
        assert list(result.ids) == [1, 2, 3, 4, 5]

    def test_large_resid_range_is_stored_compactly(self):
        result = SelectionParser("resid 1 to 1000000000").parse()
        assert isinstance(result, ResId)
        assert isinstance(result.ids, range)
        assert result.eval({"resid": 999999999})

    def test_and_expression(self):
        result = SelectionParser("protein and backbone").parse()
        assert isinstance(result, And)

    def test_or_expression(self):
        result = SelectionParser("protein or water").parse()
        assert isinstance(result, Or)

    def test_not_expression(self):
        result = SelectionParser("not water").parse()
        assert isinstance(result, Not)

    def test_bracket(self):
        result = SelectionParser("(protein and backbone)").parse()
        assert isinstance(result, Bracket)

    def test_chain(self):
        result = SelectionParser("chain A").parse()
        assert isinstance(result, Chain)

    def test_moleculetype(self):
        result = SelectionParser("moleculetype SOL").parse()
        assert isinstance(result, Moleculetype)
        assert result.names == ["SOL"]

    def test_moleculetype_multiple_names(self):
        result = SelectionParser("moleculetype Protein_chain_A SOL").parse()
        assert isinstance(result, Moleculetype)
        assert result.names == ["Protein_chain_A", "SOL"]

    def test_name_wildcard(self):
        result = SelectionParser("name C*").parse()
        assert isinstance(result, Name)

    @pytest.mark.parametrize("atom_name", ["O5'", "NA+", "CL-", "C_1"])
    def test_name_allows_common_atom_name_characters(self, atom_name):
        selector = AtomSelector(f"name {atom_name}")
        assert selector.eval({"name": atom_name})

    def test_index_range(self):
        result = SelectionParser("index 1 to 3").parse()
        assert isinstance(result, Index)
        assert list(result.indices) == [1, 2, 3]


# ---------------------------------------------------------------------------
# AtomSelector end-to-end tests
# ---------------------------------------------------------------------------


class TestAtomSelector:
    @pytest.mark.parametrize(
        "selection, mol, expected",
        [
            ("protein and backbone", ALA_CA, True),
            ("protein and backbone", ALA_CB, False),
            ("protein and sidechain", ALA_CB, True),
            ("protein and sidechain", HOH_O, False),
            ("water", HOH_O, True),
            ("not water", HOH_O, False),
            ("resid 1 to 3 and name CA", ALA_CA, True),
            ("resid 1 to 3 and name CA", GLY_N, False),
            ("all", {"resname": "XYZ"}, True),
            ("name C*", ALA_CA, True),
            ("name C*", ALA_CB, True),
            ("name C*", GLY_N, False),
            ("resname A*", ALA_CA, True),
            ("resname A*", HOH_O, False),
            ("(resname ALA GLY) or (resname HOH and name O)", ALA_CA, True),
            ("(resname ALA GLY) or (resname HOH and name O)", HOH_O, True),
            ("(resname ALA GLY) or (resname HOH and name O)", NA_ION, False),
        ],
    )
    def test_selection_result(self, selection, mol, expected):
        selector = AtomSelector(selection)
        assert selector.eval(mol) == expected

    def test_double_not(self):
        selector = AtomSelector("not not protein")
        assert selector.eval(ALA_CA)

    def test_moleculetype_selection(self):
        assert AtomSelector("moleculetype SOL").eval(SOL_OW)
        assert not AtomSelector("moleculetype SOL").eval(PROTEIN_CA)
        assert AtomSelector("moleculetype Protein* and name CA").eval(PROTEIN_CA)
        assert AtomSelector("not moleculetype SOL").eval(PROTEIN_CA)

    def test_chain_selection(self):
        mol_a = {"resname": "ALA", "name": "CA", "chain": "A"}
        mol_b = {"resname": "ALA", "name": "CA", "chain": "B"}
        assert AtomSelector("chain A and protein").eval(mol_a)
        assert not AtomSelector("chain B and protein").eval(mol_a)
        assert AtomSelector("chain B and protein").eval(mol_b)

    def test_chain_selection_without_chain_data_raises(self):
        # Topology-derived atom records carry no chain id; silently matching
        # nothing would hide the mistake, so the selector must fail loudly.
        with pytest.raises(ValueError, match="no chain information"):
            AtomSelector("chain A").eval({"resname": "ALA", "name": "CA"})


# ---------------------------------------------------------------------------
# Error handling
# ---------------------------------------------------------------------------


class TestParseErrors:
    @pytest.mark.parametrize(
        "bad_selection",
        [
            "resid 10 to",
            "resname and",
            "( resid 1",
            "name ca and",
            "moleculetype",
            "chain A moleculetype SOL",
        ],
    )
    def test_invalid_selection_raises(self, bad_selection):
        with pytest.raises(ValueError):
            AtomSelector(bad_selection)

    def test_parse_selection_returns_error_string_on_failure(self):
        result = parse_selection("resid 10 to")
        assert isinstance(result, str)

    def test_reverse_range_reports_the_range_error(self):
        result = parse_selection("resid 10 to 1")
        assert result == "Range end 1 is less than start 10"


@pytest.mark.parametrize(
    "text", ["resname ALA name CA", "name CA resid 1", "chain A water"]
)
def test_missing_operator_is_an_error(text):
    with pytest.raises(ValueError, match="Failed to parse"):
        AtomSelector(text)


def test_uppercase_names_that_resemble_keywords_are_valid():
    assert AtomSelector("resname ION").eval({"resname": "ION", "name": "NA"})


def test_ligand_atoms_are_not_ions():
    assert not Ion().eval({"resname": "LIG", "name": "CL"})
    assert not Ion().eval({"resname": "ACE", "name": "CA"})
    assert Ion().eval({"resname": "ION", "name": "CL"})


@pytest.mark.parametrize("resname", ["ACE", "NME", "NHE"])
def test_terminal_caps_belong_to_the_protein(resname):
    assert Protein().eval({"resname": resname, "name": "C"})
