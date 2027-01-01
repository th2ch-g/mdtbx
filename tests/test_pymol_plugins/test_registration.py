"""Run the plugin package in a real headless PyMOL process."""

import json
import subprocess
import sys

PREAMBLE = """
import json, sys
import pymol
pymol.finish_launching(["pymol", "-cq"])
from pymol import cmd
"""


def _run(code):
    result = subprocess.run(
        [sys.executable, "-c", PREAMBLE + code + "\nsys.stdout.flush()\n"],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip().splitlines()


def test_package_registers_only_core_commands():
    lines = _run("""
class Block:
    def find_spec(self, name, path=None, target=None):
        if name.endswith("_style_in_pymol"):
            raise AssertionError(f"Unexpected renderer import: {name}")
sys.meta_path.insert(0, Block())
import pymol_plugins
names = ["select_protein", "claude", "morph", "show_pca_mode_from_npz"]
styles = {"cuemol_style", "molstar_style", "chimerax_style", "blender_style", "blender_load_oxdna"}
assert not styles.intersection(cmd.keyword)
assert not styles.intersection(pymol_plugins.__all__)
assert not styles.intersection(vars(pymol_plugins))
assert not any(name.endswith("_style_in_pymol") for name in sys.modules)
assert "pymol_plugins.style_sources" not in sys.modules
print(json.dumps([name in cmd.keyword for name in names]))
""")
    assert json.loads(lines[-1]) == [True] * 4


def test_find_ssbond_uses_tleap_residue_numbers():
    lines = _run("""
import pymol_plugins
pdb = []
for serial, (resi, chain, x) in enumerate(
    [(10, "A", 0.0), (11, "A", 30.0), (10, "B", 2.0)], 1
):
    pdb.append(
        f"ATOM  {serial:5d}  SG  CYS {chain}{resi:4d}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           S"
    )
cmd.read_pdbstr("\\n".join(pdb + ["END"]), "target")
cmd.do("find_ssbond", echo=0)
pymol_plugins.find_ssbond()
""")
    assert lines[-1] == "bond SYS.1.SG SYS.3.SG"


def test_morph_interpolates_between_states():
    lines = _run("""
import pymol_plugins
cmd.pseudoatom("start_conf", pos=[0, 0, 0])
cmd.pseudoatom("end_conf", pos=[10, 0, 0])
pymol_plugins.morph("start_conf", "end_conf", name="path", steps=3)
print(json.dumps([round(float(cmd.get_coords("path", s)[0][0]), 3) for s in (1, 2, 3)]))
""")
    assert json.loads(lines[-1]) == [0.0, 5.0, 10.0]


def test_capping_one_chain_leaves_the_others_unchanged():
    lines = _run("""
import pymol_plugins
cmd.fab("AS", "pep_a", chain="A")
cmd.remove("name OXT")
for chain in "BC":
    cmd.pseudoatom(f"end_{chain}", name="OXT", chain=chain, resn="SER", pos=[50, 0, 0])
pymol_plugins.addnme("chain A or chain D")
pymol_plugins.addace("chain A")
queries = ("name OXT", "resn NME and name N", "resn SER and name C and neighbor resn NME",
           "resn ALA and name N and neighbor resn ACE")
print(json.dumps([cmd.count_atoms(query) for query in queries]))
""")
    assert json.loads(lines[-1]) == [2, 1, 1, 1]


def test_renumbering_uses_elements_and_keeps_going_after_a_name_change():
    lines = _run("""
import pymol_plugins
cmd.pseudoatom("lig", name="CL7", elem="Cl", pos=[0, 0, 0])
cmd.pseudoatom("lig", name="C9", elem="C", pos=[3, 0, 0])
pymol_plugins.rename_atomname_renumber("lig and name CL7+C9")
names = []
cmd.iterate("lig", "names.append(name)", space={"names": names})
print(json.dumps(names))
""")
    assert json.loads(lines[-1]) == ["CL1", "C1"]


def test_plddt_coloring_includes_exactly_one_hundred():
    lines = _run("""
import pymol_plugins
cmd.pseudoatom("m", pos=[0, 0, 0], b=100.0)
pymol_plugins.color_plddt("m")
colors = []
cmd.iterate("m", "colors.append(color)", space={"colors": colors})
print(json.dumps([round(v, 2) for v in cmd.get_color_tuple(colors[0])]))
""")
    assert json.loads(lines[-1]) == [0.0, 0.33, 0.84]


def test_short_arrow_points_toward_its_target():
    lines = _run("""
import pymol_plugins
calls = []
cmd.load_cgo = lambda obj, name: calls.append(obj)
pymol_plugins.cgo_arrow([0, 0, 0], [0, 0, 0.5], radius=0.5, color="red")
print(json.dumps(calls[0][1:7]))
""")
    start_z, head_z = json.loads(lines[-1])[2::3]
    assert 0 <= head_z <= 0.5 and start_z == 0
