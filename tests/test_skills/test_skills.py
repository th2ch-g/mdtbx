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


def test_gromacs_references_without_dois_and_gaussian_revision(tmp_path, monkeypatch):
    log = tmp_path / "md.log"

    def citation(body):
        return (
            "++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++\n"
            + body
            + "\n------ ----- --- Thank You ---\n"
        )

    log.write_text(
        citation(
            "U. Essmann et al.\nA smooth particle mesh Ewald method\nJ. Chem. Phys. 103 (1995) pp. 8577-8592"
        )
        + citation(
            "S. Miyamoto and P. A. Kollman\nSETTLE: An Analytical Version of the SHAKE and RATTLE Algorithms for Rigid\nWater Models\nJ. Comp. Chem. 13 (1992) pp. 952-962"
        )
        + citation(
            "T. Okabe et al.\nReplica-exchange {M}onte {C}arlo method for the isobaric-isothermal ensemble\nChem. Phys. Lett. 335 (2001) pp. 435-439"
        )
        + citation(
            "B. Hess\nP-LINCS: A Parallel Linear Constraint Solver for molecular simulation\nJournal of Chemical Theory and Computation 4 (2008) pp. 116-122"
        )
        + citation(
            "DOI: https://doi.org/10.1002/(SICI)1096-987X(199709)18:12<1463::AID-JCC4>3.0.CO;2-H"
        )
        + "Gaussian 16: AS64L-G16RevC.02  7-Dec-2021\n"
    )
    monkeypatch.setattr(
        sys,
        "argv",
        ["cite.py", "--log", str(log), "--used", "gaussian", "-o", str(tmp_path)],
    )
    assert cite.main() == 0
    entries = cite.read_bibliography(tmp_path / "citations.bib")
    assert {
        "essmann1995pme",
        "miyamoto1992settle",
        "okabe2001replica",
        "hess1997lincs",
        "hess2008plincs",
    } <= entries.keys()
    assert "{C}.02" in entries["g16"]
    log.write_text(
        log.read_text()
        + "Gaussian 16, Revision C.01,\n"
        + citation("A smooth particle mesh Ewald method (2021)")
    )
    assert cite.main() == 1
    text = (tmp_path / "CITATIONS.md").read_text()
    assert "multiple Gaussian" in text and "without DOI" in text
    assert "g16" not in cite.read_bibliography(tmp_path / "citations.bib")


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


def test_citations_distinguish_residue_parameters_from_loaded_defaults():
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    facts = [{"system": {"residues": {"ALA": 2, "SEP": 1}}}]
    inputs = {
        "tleap.in": "source leaprc.protein.ff14SB\nsource leaprc.gaff2\nsource leaprc.GLYCAM_06j-1\n"
    }
    assert any("SEP" in issue for issue in cite.unresolved(methods, facts, inputs, []))
    inputs["tleap.in"] += "source leaprc.phosaa14SB\n"
    assert cite.unresolved(methods, facts, inputs, []) == []
    keys = {
        key for item in cite.detect(methods, facts, inputs, []) for key in item["cite"]
    }
    assert "raguette2024phosaa" in keys and "Wang2004" not in keys
    facts[0]["system"]["residues"].update(LIG=1, XXX=1)
    inputs["tleap.in"] += "loadamberparams parm/LIG.frcmod\nloadoff parm/LIG.lib\n"
    used = ["gen_am1bcc"]
    issues = cite.unresolved(methods, facts, inputs, used)
    assert len(issues) == 1 and "XXX" in issues[0]
    assert any(
        "Wang2004" in item["cite"] for item in cite.detect(methods, facts, inputs, used)
    )


@pytest.mark.parametrize(
    "water,reference", [("opc", "sengupta2021monovalent"), ("tip3p", "joung2008ions")]
)
def test_ion_citations_are_specific_to_the_water_and_ion(water, reference):
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    ions = {"Na+(+1)": 4, "Cl-(-1)": 4}
    facts = [{"system": {"ions": ions}}]
    inputs = {"tleap.in": f"source leaprc.water.{water}"}
    keys = {
        key for item in cite.detect(methods, facts, inputs, []) for key in item["cite"]
    }
    assert keys & {"sengupta2021monovalent", "joung2008ions"} == {reference}
    assert cite.unresolved(methods, facts, inputs, []) == []
    ions["Mg2+(+2)"] = 1
    assert any("Mg2+" in issue for issue in cite.unresolved(methods, facts, inputs, []))


def test_uncovered_force_fields_need_confirmation():
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    inputs = {
        "tleap.in": "source leaprc.protein.ff14SB\nsource leaprc.protein.ff19SB\nsource leaprc.water.opc3\nsource leaprc.lipid17"
    }
    facts = [
        {"system": {"residues": {"ALA": 1, "DA5": 1}, "water": 1, "lipids": {"PC": 1}}}
    ]
    assert "ff14SB protein force field" not in {
        m["method"] for m in cite.detect(methods, facts, inputs, [])
    }
    problems = cite.unresolved(methods, facts, inputs, [])
    for name in ("water", "protein", "lipids", "nucleic acids"):
        assert f"the force field of {name} was not identified" in problems


@pytest.mark.parametrize("library", [False, True])
def test_citation_recognizes_ligand_unit_when_filenames_differ(library):
    methods = yaml.safe_load((CITE / "methods.yaml").read_text())
    inputs = {"tleap.in": "source leaprc.gaff2\nloadamberparams params.frcmod\n"}
    if library:
        inputs["tleap.in"] += "loadoff ligand.lib\n"
        inputs["ligand.lib"] = (
            "!!index array str\n!entry.LIG.unit.atoms table str name\n"
        )
    else:
        inputs["tleap.in"] += "LIG = loadmol2 ligand.mol2\n"
    facts = [{"system": {"residues": {"LIG": 1}}}]
    assert cite.unresolved(methods, facts, inputs, ["gen_resp"]) == []
    found = cite.detect(methods, facts, inputs, ["gen_resp"])
    assert "Wang2004" in {key for item in found for key in item["cite"]}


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
