"""Work out which publications a calculation has to cite.

Methods are detected from the facts written by md-check, from input files, and
from the commands and libraries named with --used. Nothing is guessed: whatever
cannot be matched is listed as unresolved.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import yaml

SKILL = Path(__file__).resolve().parents[1]
NO_SEPARATE_CITATION = {
    "cmd",
    "skill",
    "opt_perf",
    "find_bond",
    "gen_posres",
    "mv_crds_mol2",
    "setup_fep",
    "run_fep",
    "equilibrate_fep",
    "optimize_fep_schedule",
    "assemble_hybrid_system",
    "analyze_rbfe",
    "pca",
}
PROTEIN_RESIDUES = set(
    """
    ACE NME NHE ALA ARG ASH ASN ASP CYM CYS CYX GLH GLN GLU GLY HID HIE HIP HIS
    HYP ILE LEU LYN LYS MET PHE PRO SER THR TRP TYR VAL
    """.split()
)
NUCLEIC_RESIDUES = {
    base + end
    for base in ("DA", "DC", "DG", "DT", "A", "C", "G", "U", "RA", "RC", "RG", "RU")
    for end in ("", "3", "5")
}


def read_bibliography(path):
    text = Path(path).read_text(encoding="utf-8")
    entries = {}
    for block in re.split(r"(?m)^(?=@\w+\{)", text)[1:]:
        key = re.match(r"@\w+\{([^,\s]+)", block)[1]
        end = _entry_end(block)
        entries[key] = block[:end]
    return entries


def _entry_end(block):
    depth = 0
    for index, character in enumerate(block):
        depth += (character == "{") - (character == "}")
        if character == "}" and depth == 0:
            return index + 1
    raise ValueError(f"unbalanced BibTeX entry: {block[:60]}")


def _field(entry, name):
    match = re.search(rf"(?im)^\s*{name}\s*=\s*[{{\"](.*?)[}}\"],?\s*$", entry)
    return match[1] if match else None


def _doi(value):
    return re.sub(r"^https?://(dx\.)?doi\.org/", "", value.lower())


def _legacy_reference(text, bibliography):
    def normalize(value):
        return re.sub(r"[\W_]+", "", value.casefold())

    body = normalize(
        re.sub(r"\bRATTLE Algorithms\b", "RATTLE algorithm", text, flags=re.I)
    )
    years = set(re.findall(r"\((\d{4})\)", text))
    candidates = [
        key
        for key, entry in bibliography.items()
        if _field(entry, "year") in years
        and (title := _field(entry, "title"))
        and normalize(title) in body
    ]
    return candidates[0] if len(candidates) == 1 else None


def log_citations(text):
    """Return the references GROMACS asks for, as {doi: text}."""
    requests = {}
    for block in re.findall(
        r"PLEASE READ AND CITE THE FOLLOWING REFERENCE \+*\n(.*?)\n-+ -+ --- Thank",
        text,
        re.DOTALL,
    ):
        doi = re.search(r"(?:DOI:\s*|https?://(?:dx\.)?doi\.org/)(\S+)", block, re.I)
        body = " ".join(block.split())
        requests[_doi(doi[1]) if doi else body] = body
    return requests


def used_tools(names, records):
    used = {name.lower() for name in names}
    for record in records:
        for scope in [
            record,
            *record.get("runs", {}).values(),
            *record.get("stages", {}).values(),
        ]:
            for evidence in scope.get("evidence", {}).values():
                words = evidence["command"].split()
                used |= {Path(word).name.lower() for word in words}
    return used


def _nonstandard(system):
    ions = {name.partition("(")[0] for name in system.get("ions", {})}
    lipids = {name for label in system.get("lipids", {}) for name in label.split("-")}
    return (
        set(system.get("residues", {}))
        - PROTEIN_RESIDUES
        - NUCLEIC_RESIDUES
        - ions
        - lipids
    )


def _ligands(inputs):
    names = set()
    libraries = {}
    for name, text in inputs.items():
        if text.startswith("!!index array str"):
            libraries[Path(name).name] = set(
                re.findall(r"(?m)^!entry\.(\w+)\.unit\.atoms table", text)
            )
    for text in inputs.values():
        files = re.findall(
            r'(?im)^\s*(loadoff|loadamberparams)\s+["\x27]?([^"\x27\s]+)', text
        )
        parameters = {
            Path(p).stem for cmd, p in files if cmd.lower() == "loadamberparams"
        }
        if not parameters:
            continue
        names.update(re.findall(r"(?im)^\s*(\w+)\s*=\s*loadmol2\s+", text))
        for cmd, path in files:
            if cmd.lower() == "loadoff":
                library = Path(path)
                names.update(libraries.get(library.name, {library.stem} & parameters))
    return names


def system_features(facts):
    system = facts.get("system", {})
    residues = set(system.get("residues", {}))
    features = {key for key in ("bond_constraints", "settles") if system.get(key)}
    if residues & PROTEIN_RESIDUES:
        features.add("protein")
    if residues & NUCLEIC_RESIDUES:
        features.add("nucleic acids")
    if system.get("water"):
        features.add("water")
    if system.get("ions"):
        features.add("ions")
    if system.get("lipids"):
        features.add("lipids")
    if _nonstandard(system):
        features.add("nonstandard")
    return features, residues


def _matches(when, facts, inputs, used):
    """Return the evidence for a method, or None when a condition fails."""
    evidence = []
    features, residues = system_features(facts)
    for kind, wanted in when.items():
        if kind == "mdp":
            for key, pattern in wanted.items():
                value = str(facts.get("mdp", {}).get(key, ""))
                if not re.fullmatch(pattern, value, re.IGNORECASE):
                    return None
                evidence.append(f"{key} = {value} (TPR)")
        elif kind == "input":
            if when.get("system") == "protein" and any(
                re.search(r"(?im)^\s*source\s+leaprc\.protein\.(?!ff14SB\b)", text)
                for text in inputs.values()
            ):
                return None
            hits = [
                (name, match[0])
                for name, text in inputs.items()
                if (match := re.search(wanted, text, re.IGNORECASE))
            ]
            if not hits:
                return None
            evidence.append(f"{hits[0][1]} in {hits[0][0]}")
        elif kind in {"residues", "ions", "ligands"}:
            candidates = residues
            if kind == "ions":
                candidates = facts.get("system", {}).get("ions", {})
            if kind == "ligands":
                candidates = _nonstandard(facts.get("system", {})) & _ligands(inputs)
            flags = re.IGNORECASE if kind == "ions" else 0
            hits = sorted(
                name for name in candidates if re.fullmatch(wanted, name, flags)
            )
            if not hits:
                return None
            evidence.append(f"{kind} {', '.join(hits)}")
        elif kind == "system":
            if wanted not in features:
                return None
            evidence.append(f"{wanted} in the system")
        elif kind == "used":
            hits = sorted(
                name for name in used if re.fullmatch(wanted, name, re.IGNORECASE)
            )
            if not hits:
                return None
            evidence.append(f"used {', '.join(hits)}")
        else:
            raise ValueError(f"unknown condition: {kind}")
    return evidence


def detect(methods, all_facts, inputs, used):
    found = []
    for method in methods:
        for facts in all_facts or [{}]:
            evidence = _matches(method["when"], facts, inputs, used)
            if evidence:
                found.append({**method, "evidence": evidence})
                break
    return found


def unresolved(methods, all_facts, inputs, declared, *, used=None):
    """Name what the calculation used but no method covers."""
    problems = []
    for facts in all_facts:
        for key in ("tcoupl", "pcoupl", "coulombtype", "constraint-algorithm"):
            value = str(facts.get("mdp", {}).get(key, "No"))
            patterns = [
                method["when"]["mdp"][key]
                for method in methods
                if key in method["when"].get("mdp", {})
            ]
            if value.lower() not in {"no", "cut-off", "none"} and not any(
                re.fullmatch(pattern, value, re.IGNORECASE) for pattern in patterns
            ):
                problems.append(f"{key} = {value} has no known reference")
        features, _residues = system_features(facts)
        for feature in ("protein", "nucleic acids", "water", "lipids"):
            if (
                feature in features
                and sum(
                    1
                    for method in methods
                    if method["when"].get("system") == feature
                    and _matches(method["when"], facts, inputs, used or declared)
                )
                != 1
            ):
                problems.append(f"the force field of {feature} was not identified")
        system = facts.get("system", {})
        for kind, names in (
            ("residues", _nonstandard(system)),
            ("ions", system.get("ions", {})),
        ):
            for name in sorted(names):
                single = {"system": {kind: {name: 1}}}
                hits = [
                    method["method"]
                    for method in methods
                    if (
                        kind in method["when"]
                        or kind == "residues"
                        and "ligands" in method["when"]
                    )
                    and _matches(method["when"], single, inputs, used or declared)
                ]
                if len(hits) != 1:
                    problems.append(
                        f"confirm the force field for {name} ({', '.join(hits) or 'no match'})"
                    )
    for name in declared:
        if name.lower() in NO_SEPARATE_CITATION:
            continue
        if not any(
            re.fullmatch(method["when"]["used"], name, re.IGNORECASE)
            for method in methods
            if "used" in method["when"]
        ):
            problems.append(f"{name} has no known reference")
    return list(dict.fromkeys(problems))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--facts", nargs="+", default=[], help="md-check facts JSON")
    parser.add_argument("--log", nargs="+", default=[], help="mdrun logs")
    parser.add_argument(
        "--input", nargs="+", default=[], help="tleap, topology, PLUMED, or QM files"
    )
    parser.add_argument(
        "--record", nargs="+", default=[], help="protocol.record.json files"
    )
    parser.add_argument(
        "--used", nargs="+", default=[], help="mdtbx commands and libraries used"
    )
    parser.add_argument("-o", "--outdir", default=".")
    args = parser.parse_args()

    methods = yaml.safe_load((SKILL / "methods.yaml").read_text(encoding="utf-8"))
    bibliography = read_bibliography(SKILL / "reference.bib")
    all_facts = [json.loads(Path(path).read_text()) for path in args.facts]
    inputs = {
        path: Path(path).read_text(errors="replace") for path in args.input + args.log
    }
    records = [json.loads(Path(path).read_text()) for path in args.record]
    used = used_tools(args.used, records)
    found = detect(methods, all_facts, inputs, used)
    problems = unresolved(methods, all_facts, inputs, args.used, used=used)

    by_doi = {
        _doi(doi): key
        for key, entry in bibliography.items()
        if (doi := _field(entry, "doi"))
    }
    requested = {}
    versions = set()
    for path in args.log:
        requested |= log_citations(inputs[path])
        versions |= set(re.findall(r"GROMACS version:\s+(\S+)", inputs[path]))
    revisions = {
        revision.upper()
        for text in inputs.values()
        for revision in re.findall(
            r"Gaussian 16(?:\s*:\s*\S*?-G16Rev|,\s*Revision\s+)([A-Z]\.\d+)", text, re.I
        )
    }
    versions.update(f"Gaussian Rev{rev}" for rev in revisions)
    requested_keys = []
    for doi, text in requested.items():
        if doi == text:
            key = _legacy_reference(text, bibliography)
            if key:
                requested_keys.append(key)
            else:
                problems.append(
                    f"cannot uniquely identify GROMACS reference without DOI: {text}"
                )
        elif doi in by_doi:
            requested_keys.append(by_doi[doi])
        else:
            problems.append(f"requested by GROMACS but not bundled: {text}")

    keys = list(
        dict.fromkeys([key for item in found for key in item["cite"]] + requested_keys)
    )
    if "g16" in keys and revisions:
        if len(revisions) > 1:
            problems.append(
                "multiple Gaussian 16 revisions: " + ", ".join(sorted(revisions))
            )
            keys.remove("g16")
        else:
            revision = next(iter(revisions))
            bibliography["g16"] = re.sub(
                r"(\{R\}evision )\{[A-Z]\}\.\d+",
                rf"\g<1>{{{revision[0]}}}{revision[1:]}",
                bibliography["g16"],
            )
    if not keys:
        problems.append("no method was detected")
    lines = ["# Citations", ""]
    if versions:
        lines += [f"Versions read from logs: {', '.join(sorted(versions))}", ""]
    if problems:
        lines += ["## To confirm", "", *(f"- {item}" for item in problems), ""]
    lines += ["## Methods", "", "| method | cite | evidence |", "| --- | --- | --- |"]
    for item in found:
        lines.append(
            f"| {item['method']} | {', '.join(item['cite'])} | "
            f"{'; '.join(item['evidence'])} |"
        )
    if requested_keys:
        lines.append(
            f"| requested in the GROMACS log | {', '.join(requested_keys)} | log |"
        )
    lines += ["", "## References", ""]
    for key in keys:
        entry = bibliography[key]
        parts = [_field(entry, name) for name in ("title", "journal", "year", "doi")]
        lines.append(f"- `{key}`: " + ". ".join(part for part in parts if part))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "CITATIONS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (outdir / "citations.bib").write_text(
        "\n\n".join(bibliography[key] for key in keys) + "\n", encoding="utf-8"
    )
    print(json.dumps({"cited": keys, "to_confirm": problems}, indent=2))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
