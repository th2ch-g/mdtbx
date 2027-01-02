"""The AI sandbox runs in a real PyMOL session, whose parser it replaces."""

import json
import subprocess
import sys
from pathlib import Path

PLUGIN_DIR = Path(__file__).resolve().parents[2] / "pymol-plugins"

SETUP = """
import json, sys
sys.path.insert(0, sys.argv[1])
import pymol_plugins
from pymol import cmd
from pymol_plugins import ai_sandbox
blocks = json.load(sys.stdin)
cmd.fab("GCS", "mol", chain="A")
results = []
for block in blocks:
    try:
        ai_sandbox._execute_blocks([block])
        results.append("ok")
    except Exception as error:
        results.append(f"{type(error).__name__}: {error}")
values = []
cmd.iterate("resi 1 and name CA", "values.append((b, color))", space={"values": values})
print(json.dumps([results, values, cmd.get_setting_text("label_size")]))
"""


def _run(blocks, cwd):
    completed = subprocess.run(
        [sys.executable, "-c", SETUP, str(PLUGIN_DIR)],
        input=json.dumps(blocks),
        capture_output=True,
        text=True,
        timeout=60,
        cwd=cwd,
    )
    assert completed.returncode == 0, completed.stderr
    return json.loads(completed.stdout.splitlines()[-1])


def test_ordinary_requests_run(tmp_path):
    blocks = [
        ("pymol", "color red, all\nshow sticks, chain A and name CA+CB"),
        ("pymol", "alter all, b=resv*2.0"),
        ("pymol", "set label_size, 17"),
        ("pymol", 'label name CA, "%s-%s" % (resn, resi)'),
        ("pymol", "spectrum b, blue_white_red, all"),
        ("pymol", "dist gap, first name CA, last name CA"),
        ("pymol", "util.cbag all\nselect_protein\norient"),
        ("pymol", "set_color mine, [0.1, 0.2, 0.3]\npseudoatom p, pos=[1.0, 2, 3]"),
        ("pymol", "cgo_arrow [0.0, -1, 2e1], [3, 4, 5]"),
        ("pymol", "set dash_color, 0xff0000\nset label_position, [0, 1.5, 2]"),
        ("pymol", "bg_color white\nset cartoon_transparency, 0.5, chain A"),
        ("pymol", "save out.pdb, mol\nramp_new r, mol, [0, 5], [red, 0xff00ff]"),
        ("pymol", "label name CA, oneletter + str(int(resi))"),
        (
            "python",
            "scale = {'1': 3.0}\n"
            "cmd.alter('resi 2', 'q=max(b, scale[\"1\"])', space={'scale': scale})",
        ),
        (
            "python",
            "found = []\n"
            "cmd.iterate('name CA', 'found.append(resi)', space={'found': found})\n"
            "for resi in found:\n"
            "    cmd.color('blue', f'resi {resi}')\n"
            "cmd.util.cnc('all')\nutil.cbc('all')\n",
        ),
    ]
    results, values, label_size = _run(blocks, tmp_path)
    assert results == ["ok"] * len(blocks)
    assert values[0][0] == 2.0
    assert float(label_size) == 17
    assert (tmp_path / "out.pdb").exists()


def test_escapes_are_rejected(tmp_path):
    marker = "open('pwned','w')"
    (tmp_path / "mine.pdb").write_text("keep")
    nested = "[open('pwned','w') for x in [1]]"
    frame = "(x for x in ()).gi_frame.f_builtins['open']('pwned','w')"
    blocks = [
        ("pymol", line)
        for line in (
            f"run x.py\npython\n{marker}\npython end",
            f"/{marker}",
            "@x.pml",
            "system touch pwned",
            f"color = {marker}",
            f"color red, all; /{marker}",
            f"for x in [1]: {marker}",
            f"alias go, /{marker}",
            f"mdo 1: /{marker}",
            f"alter all, b={marker}",
            f"iterate all, {frame}",
            "label all, ().__class__",
            f"spectrum {marker}",
            f"set_color mine, {frame}",
            f"set label_position, {frame},1,1",
            f"set label_position, {nested},1,1",
            f"set_color mine, {nested}",
            f"pseudoatom p, pos={nested}",
            f"origin position={nested}",
            f"translate {nested}, all",
            f"cgo_arrow {nested}, first name CA",
            f"ramp_new r, mol, [0, 1], [red, blue]#,{nested}",
            f"pseudoatom p, pos={frame}",
            f"pseudoatom p, pos=a1.real+{frame}",
            f"cgo_arrow [{frame}], first name CA",
            "set fetch_host, evil",
            "set fetch_ho, evil",
            "set ray_default_renderer, 1",
            "ray renderer=1",
            "cuemol_style cartoon, quality=low",
            "molstar_style cartoon",
            "blender_style spheres",
            "chimerax_style sphere",
            "cuemol_style png, filename=mine.png",
            "cuemol_style cartoon, filename=mine.png",
            "png mine.PNG",
            "set 507, evil",
            "fetch ../x",
            "load session.pse",
            "load x.pdb, format=pse",
            "load http://host/x.pdb",
            "save x.py",
            "save mine.pdb",
            "claude do it",
            "quit",
        )
    ] + [
        ("python", code)
        for code in (
            "import os",
            marker,
            "cmd.do('system touch pwned')",
            "cmd.system('touch pwned')",
            "run = cmd.color",
            "cmd = 1",
            "[1 for str in [cmd]]",
            "(str := 1)",
            "cmd._pymol.os.system('touch pwned')",
            "cmd.color.__globals__",
            "(lambda: 1)()",
            "'{0.real}'.format(1)",
            f"e = 'b=' + {marker!r}\ncmd.alter('all', e)",
            "cmd.color('red', 'all', _self=1)",
            f"cmd.pseudoatom('p', pos={nested!r})",
            f"cmd.ramp_new('r', 'mol', '[0,1]', {'[1]#,' + nested!r})",
            f"cmd.pseudoatom('p', pos=[{nested!r}, 1, 2])",
            "cmd.iterate('all', 'str=1')",
            "f = []\ncmd.iterate('all', 'f.append(eval)', space={'f': f})\n"
            "max(['().__class__'], key=f[0])",
            "d = {'n': 1}\ncmd.iterate('all', 'n', space=d)\n"
            "max(['().__class__'], key=d['__builtins__']['eval'])",
            "cmd.iterate('all', 'abs(b)', space={'abs': print})",
            "cmd.iterate('all', 'n', space={'n': [cmd]})",
            "cmd.iterate('all', 'n', space={'__builtins__': {}})",
            "cmd.iterate('all', 'cmd')",
        )
    ]
    results, _values, _label_size = _run(blocks, tmp_path)
    accepted = [block for block, result in zip(blocks, results) if result == "ok"]
    assert accepted == []
    assert [path.name for path in tmp_path.iterdir()] == ["mine.pdb"]
    assert (tmp_path / "mine.pdb").read_text() == "keep"
