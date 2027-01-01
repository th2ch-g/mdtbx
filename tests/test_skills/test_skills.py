"""The skills must agree with the commands, files, and references they name."""

import argparse
import json
import re
import sys

import pytest
import yaml

from mdtbx.cli import create_parser
from mdtbx.utils import skill

SKILLS = skill.available()
CITE = SKILLS["md-cite"]
sys.path.insert(0, str(CITE / "scripts"))
import cite  # noqa: E402

DOCUMENTS = [path for root in SKILLS.values() for path in sorted(root.rglob("*.md"))]


def _commands():
    parser = create_parser()
    return next(
        action.choices
        for action in parser._actions
        if isinstance(action, argparse._SubParsersAction)
    )


@pytest.mark.parametrize("name", SKILLS)
def test_front_matter(name):
    metadata, body = skill.read_skill(SKILLS[name])
    assert metadata["name"] == name
    assert 40 < len(metadata["description"]) < 1024
    assert len(body.splitlines()) < 200


@pytest.mark.parametrize(
    "path", DOCUMENTS, ids=lambda path: f"{path.parts[-2]}-{path.stem}"
)
def test_commands_and_flags_exist(path):
    commands = _commands()
    text = path.read_text().replace("\\\n", " ")
    blocks = re.findall(r"```bash\n(.*?)```", text, re.DOTALL)
    prose = re.sub(r"```.*?```", "", text, flags=re.DOTALL)
    code = "\n".join([*blocks, *re.findall(r"`([^`]+)`", prose)])
    for name, rest in re.findall(r"mdtbx ([a-z]\w+)([^\n]*)", code):
        assert name in commands, f"{name} in {path}"
        if name == "cmd":
            continue
        flags = commands[name]._option_string_actions
        for flag in re.findall(
            r"(?<=\s)(--?[a-z][\w-]*)", re.sub(r'"[^"]*"', "", rest)
        ):
            assert flag in flags, f"{name} {flag} in {path}"


@pytest.mark.parametrize("name", SKILLS)
def test_named_files_exist(name):
    for path in SKILLS[name].rglob("*.md"):
        for relative in re.findall(
            r"(?<![\w)/])((?:references|scripts|assets)/[\w./-]+\.\w+)",
            path.read_text(),
        ):
            assert (SKILLS[name] / relative).is_file(), f"{relative} in {path}"


def test_every_method_has_a_reference():
    bibliography = cite.read_bibliography(CITE / "reference.bib")
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    keys = {key for method in methods for key in method["cite"]}
    assert keys <= set(bibliography)
    without_doi = {key for key in keys if not cite._field(bibliography[key], "doi")}
    assert without_doi <= {"g16", "pymol"}


def test_every_command_with_a_method_is_covered():
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    patterns = [
        method["when"]["used"] for method in methods if "used" in method["when"]
    ]
    neutral = cite.NO_SEPARATE_CITATION
    assert neutral <= set(_commands())
    assert cite.unresolved(methods, [], {}, ["gen_posres", "pca"]) == []
    for name in set(_commands()) - neutral:
        assert any(re.fullmatch(pattern, name, re.I) for pattern in patterns), name


@pytest.mark.parametrize(
    "command",
    ["analyze_fep", "analyze_fep_rest", "analyze_abfe", "pymbar", "analyze_rbfe"],
)
def test_citations_depend_on_the_actual_estimator(command):
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    detected = cite.detect(methods, [{"mdp": {"free-energy": "yes"}}], {}, {command})
    keys = {key for method in detected for key in method["cite"]}
    assert ("shirts2008mbar" in keys) == (command == "pymbar")
    assert ("bennett1976bar" in keys) == (
        command in {"analyze_fep", "analyze_fep_rest", "analyze_abfe"}
    )


def test_citations_follow_the_evidence():
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    facts = {
        "mdp": {"integrator": "md", "tcoupl": "V-rescale", "pcoupl": "Berendsen"},
        "system": {"water": 10, "residues": {"ALA": 1}, "ions": {}, "lipids": {}},
    }
    inputs = {"tleap.in": "source leaprc.protein.ff14SB\nsource leaprc.gaff2"}
    found = {item["method"] for item in cite.detect(methods, [facts], inputs, set())}
    assert "V-rescale thermostat" in found
    assert "ff14SB protein force field" in found
    # Loaded by the template but unused without a ligand.
    assert "GAFF/GAFF2 small-molecule force field" not in found
    problems = cite.unresolved(methods, [facts], inputs, ["mystery"])
    assert "pcoupl = Berendsen has no known reference" in problems
    assert "the force field of water was not identified" in problems
    assert "mystery has no known reference" in problems


def test_install_links_and_never_replaces(tmp_path):
    created = skill.install([str(tmp_path / "a")])
    assert len(created) == len(SKILLS)
    assert (tmp_path / "a" / "md-check" / "SKILL.md").is_file()
    assert skill.install([str(tmp_path / "a")]) == []
    (tmp_path / "b" / "md-run").mkdir(parents=True)
    with pytest.raises(FileExistsError):
        skill.install([str(tmp_path / "b")])
    assert [path.name for path in (tmp_path / "b").iterdir()] == ["md-run"]


def test_the_protocol_template_is_valid():
    sys.path.insert(0, str(SKILLS["md-check"] / "scripts"))
    import check

    protocol = check.load_protocol(SKILLS["md-plan"] / "assets" / "protocol.yaml")
    assert json.dumps(protocol)


def test_lincs_requires_constrained_bonds():
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    facts = {
        "mdp": {"constraint-algorithm": "Lincs", "nsteps": 0},
        "system": {"settles": True, "bond_constraints": False},
    }
    names = {m["method"] for m in cite.detect(methods, [facts], {}, set())}
    assert "LINCS constraints" not in names
    assert "SETTLE for rigid water" in names
    facts["system"]["bond_constraints"] = True
    assert "LINCS constraints" in {
        m["method"] for m in cite.detect(methods, [facts], {}, set())
    }
