"""
build/mutate unit tests

Verifies the calls into the PyMOL Mutagenesis Wizard with mocks.
"""

import types
from unittest.mock import MagicMock

import pytest


class TestMutateRun:
    def _make_args(self, structure, output, selection="chain A and resi 42"):
        return types.SimpleNamespace(
            structure=str(structure),
            selection=selection,
            mutant="VAL",
            output=str(output),
            output_prefix=None,
            rotamer=None,
            hydrogens="auto",
        )

    def test_run_invokes_mutagenesis_wizard(self, tmp_path, monkeypatch):
        from mdtbx.build import mutate

        structure = tmp_path / "input.pdb"
        structure.write_text("MODEL\nENDMDL\n")

        wizard = MagicMock()
        pymol_cmd = MagicMock()
        pymol_cmd.get_wizard.return_value = wizard
        pymol_cmd.get_names.return_value = ["target", "mutation"]
        pymol_cmd.count_states.return_value = 3
        monkeypatch.setattr(mutate, "pymol_cmd", pymol_cmd)
        monkeypatch.setattr(mutate, "_count_selected_residues", lambda _: 1)

        mutate.run(self._make_args(structure, tmp_path / "mutated"))

        pymol_cmd.wizard.assert_called_once_with("mutagenesis")
        wizard.set_mode.assert_called_once_with("VAL")
        wizard.do_select.assert_called_once_with("_mutate_input")
        wizard.apply.assert_called_once()
        pymol_cmd.save.assert_called_once()

    def test_run_rejects_multi_residue_selection(self, tmp_path, monkeypatch):
        from mdtbx.build import mutate

        structure = tmp_path / "input.pdb"
        structure.write_text("MODEL\nENDMDL\n")

        pymol_cmd = MagicMock()
        monkeypatch.setattr(mutate, "pymol_cmd", pymol_cmd)
        monkeypatch.setattr(mutate, "_count_selected_residues", lambda _: 2)

        with pytest.raises(ValueError, match="exactly one residue"):
            mutate.run(self._make_args(structure, tmp_path / "mutated"))

    def test_output_prefix_alias_is_supported(self, tmp_path, monkeypatch):
        from mdtbx.build import mutate

        structure = tmp_path / "input.pdb"
        structure.write_text("MODEL\nENDMDL\n")

        wizard = MagicMock()
        pymol_cmd = MagicMock()
        pymol_cmd.get_wizard.return_value = wizard
        pymol_cmd.get_names.return_value = ["target", "mutation"]
        pymol_cmd.count_states.return_value = 3
        monkeypatch.setattr(mutate, "pymol_cmd", pymol_cmd)
        monkeypatch.setattr(mutate, "_count_selected_residues", lambda _: 1)

        args = self._make_args(structure, tmp_path / "mutated.pdb")
        args.output_prefix = str(tmp_path / "prefix")
        mutate.run(args)

        saved_path = pymol_cmd.save.call_args.args[0]
        assert saved_path.endswith("prefix.pdb")

    @pytest.mark.parametrize("rotamer", [None, 1, 3])
    def test_requested_rotamer_is_selected(self, tmp_path, monkeypatch, rotamer):
        from mdtbx.build import mutate

        pymol_cmd = MagicMock()
        pymol_cmd.get_names.return_value = ["target", "mutation"]
        pymol_cmd.count_states.return_value = 3
        monkeypatch.setattr(mutate, "pymol_cmd", pymol_cmd)
        monkeypatch.setattr(mutate, "_count_selected_residues", lambda _: 1)
        structure = tmp_path / "input.pdb"
        structure.write_text("MODEL\nENDMDL\n")
        args = self._make_args(structure, tmp_path / "out.pdb")
        args.rotamer = rotamer

        mutate.run(args)

        expected = [] if rotamer is None else [((rotamer,),)]
        assert pymol_cmd.frame.call_args_list == expected

    @pytest.mark.parametrize(
        ("names", "rotamer", "message"),
        [(["target", "mutation"], 4, "has 3 rotamers"), (["target"], None, "N, C")],
    )
    def test_nothing_is_saved_without_a_valid_rotamer(
        self, tmp_path, monkeypatch, names, rotamer, message
    ):
        from mdtbx.build import mutate

        pymol_cmd = MagicMock()
        pymol_cmd.get_names.return_value = names
        pymol_cmd.count_states.return_value = 3
        monkeypatch.setattr(mutate, "pymol_cmd", pymol_cmd)
        monkeypatch.setattr(mutate, "_count_selected_residues", lambda _: 1)
        structure = tmp_path / "input.pdb"
        structure.write_text("MODEL\nENDMDL\n")
        args = self._make_args(structure, tmp_path / "out.pdb")
        args.rotamer = rotamer

        with pytest.raises(ValueError, match=message):
            mutate.run(args)
        pymol_cmd.save.assert_not_called()
