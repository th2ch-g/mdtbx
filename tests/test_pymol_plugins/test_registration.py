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


def test_package_works_without_any_renderer():
    lines = _run("""
class Block:
    def find_spec(self, name, path=None, target=None):
        if name.endswith("_style_in_pymol"):
            raise ModuleNotFoundError(f"No module named {name!r}", name=name)
sys.meta_path.insert(0, Block())
import pymol_plugins
names = ["select_protein", "claude", "morph", "show_pca_mode_from_npz"]
print(json.dumps([name in cmd.keyword for name in names]))
print(json.dumps("cuemol_style" in cmd.keyword))
""")
    assert json.loads(lines[-2]) == [True] * 4
    assert json.loads(lines[-1]) is False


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
