import hashlib
import json
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path

from ..logger import generate_logger
from .proc import run_cmd
from .paths import fingerprint
from .gmx_log import verify_mdrun, IncompleteRunError

LOGGER = generate_logger(__name__)

FEP_MANIFEST = "fep_manifest.json"
FEP_SCHEMA_VERSION = 1
KJ_TO_KCAL = 1.0 / 4.184


def hrex_input(stride):
    return (
        "p: POSITION ATOM=1 NOPBC\n"
        f"PRINT ARG=p.x STRIDE={stride} FILE=hrex-position.dat\n"
    )


def verify_plumed(base, manifest):
    path = base.resolve() / "plumed.dat"
    if manifest.get("plumed_file") != path.name or not manifest.get("plumed_sha256"):
        raise ValueError(
            "Unverified PLUMED input. Repeat setup_fep_rest in a new directory"
        )
    if path.is_symlink() or fingerprint(path) != manifest["plumed_sha256"]:
        raise ValueError(f"PLUMED input changed since setup: {path}")
    stride = manifest.get("plumed_stride")
    if type(stride) is not int or stride <= 0 or path.read_text() != hrex_input(stride):
        raise ValueError(
            f"Expected the unbiased PLUMED monitor from setup_fep_rest: {path}"
        )
    return path


def add_rbfe_args(parser):
    parser.add_argument("--rbfe-leg", choices=("complex", "solvent"))
    parser.add_argument("--ligand-a", help="RBFE initial ligand identifier")
    parser.add_argument("--ligand-b", help="RBFE final ligand identifier")


def rbfe_metadata(args, topology, mode):
    leg = getattr(args, "rbfe_leg", None)
    a, b = (getattr(args, key, None) for key in ("ligand_a", "ligand_b"))
    if leg is None and a is None and b is None:
        return None
    if mode != "transform" or not leg:
        raise ValueError("RBFE requires transform mode and --rbfe-leg")
    result = {"leg": leg, "topology_sha256": fingerprint(topology)}
    assembly = topology.with_name("assembly_manifest.json")
    if re.search(r'(?m)^\s*#include\s+"hybrid\.itp"', topology.read_text()):
        data = json.loads(assembly.read_text()) if assembly.is_file() else {}
        for key, name in (
            ("hybrid_sha256", "hybrid.itp"),
            ("atomtypes_sha256", "hybrid_atomtypes.itp"),
        ):
            if (
                name == "hybrid_atomtypes.itp"
                and not topology.with_name(name).exists()
                and key not in data
            ):
                continue
            result[key] = fingerprint(topology.with_name(name))
            if key in data and data[key] != result[key]:
                raise ValueError(f"Changed hybrid input: {name}")
        for key, value in (("ligand_a", a), ("ligand_b", b)):
            if (
                value is not None
                and data.get(key) is not None
                and value != str(data[key])
            ):
                raise ValueError(f"{key} differs from the PMX mapping")
        a = a if a is not None else data.get("ligand_a")
        b = b if b is not None else data.get("ligand_b")
    if not a or not b or str(a) == str(b):
        raise ValueError("Supply distinct --ligand-a and --ligand-b for RBFE")
    return {**result, "ligand_a": str(a), "ligand_b": str(b)}


FEP_MDP_KEYS = {
    "free-energy",
    "init-lambda",
    "init-lambda-state",
    "init-lambda-weights",
    "delta-lambda",
    "temperature-lambdas",
    "fep-lambdas",
    "coul-lambdas",
    "vdw-lambdas",
    "bonded-lambdas",
    "restraint-lambdas",
    "mass-lambdas",
    "calc-lambda-neighbors",
    "dhdl-derivatives",
    "dhdl-print-energy",
    "separate-dhdl-file",
    "nstdhdl",
    "couple-moltype",
    "couple-lambda0",
    "couple-lambda1",
    "couple-intramol",
    "sc-alpha",
    "sc-power",
    "sc-r-power",
    "sc-sigma",
    "sc-coul",
}


def _normalize_mdp_key(key):
    # GROMACS ignores case, hyphens, and underscores in names.
    return key.strip().lower().replace("_", "").replace("-", "")


def render_fep_mdp(base_text, settings, *, remove_prefixes=()):
    normalized_settings = {
        _normalize_mdp_key(key): (key, str(value)) for key, value in settings.items()
    }
    normalized_prefixes = {_normalize_mdp_key(prefix) for prefix in remove_prefixes}
    controlled_keys = {
        *(_normalize_mdp_key(key) for key in FEP_MDP_KEYS),
        *normalized_settings,
    }
    emitted = set()
    lines = []

    for line in base_text.splitlines(keepends=True):
        setting = line.partition(";")[0]
        key, separator, _value = setting.partition("=")
        if not separator:
            lines.append(line)
            continue

        normalized_key = _normalize_mdp_key(key)
        remove_by_prefix = normalized_key.startswith(tuple(normalized_prefixes))
        if normalized_key not in controlled_keys and not remove_by_prefix:
            lines.append(line)
            continue
        if normalized_key not in normalized_settings or normalized_key in emitted:
            continue

        output_key, output_value = normalized_settings[normalized_key]
        lines.append(f"{output_key:<24} = {output_value}\n")
        emitted.add(normalized_key)

    if lines and not lines[-1].endswith("\n"):
        lines[-1] += "\n"
    if lines and lines[-1].strip():
        lines.append("\n")
    lines.append("; mdtbx FEP settings\n")
    for normalized_key, (output_key, output_value) in normalized_settings.items():
        if normalized_key not in emitted:
            lines.append(f"{output_key:<24} = {output_value}\n")
    return "".join(lines)


def resolve_temperature(texts, requested=None):
    """Return the single temperature of MDP texts, or the requested one."""
    found = set()
    for text in texts:
        values = []
        for line in text.splitlines():
            key, separator, value = line.partition(";")[0].partition("=")
            if separator and _normalize_mdp_key(key) == "reft":
                values += [float(item) for item in value.split()]
        if not values:
            raise ValueError("An MDP file has no ref_t; set it there")
        found.update(values)
    listed = ", ".join(f"{value:g}" for value in sorted(found))
    if requested is None:
        if len(found) != 1:
            raise ValueError(
                f"The MDP files need one common ref_t (found: {listed}); "
                "set it there or give --temperature"
            )
        requested = found.pop()
    elif found != {requested}:
        LOGGER.warning(
            "--temperature %g K replaces ref_t of the MDP files (%s)", requested, listed
        )
    if not math.isfinite(requested) or requested <= 0:
        raise ValueError("Temperature must be positive")
    return requested


def temperature_mdp_overrides(base_text, temperature):
    if not math.isfinite(temperature) or temperature <= 0:
        raise ValueError("Temperature must be positive")
    overrides = {}
    for line in base_text.splitlines():
        setting = line.partition(";")[0]
        key, separator, value = setting.partition("=")
        if not separator:
            continue
        normalized_key = _normalize_mdp_key(key)
        if normalized_key == "reft":
            count = len(value.split())
            if count:
                overrides["ref-t"] = " ".join(f"{temperature:g}" for _ in range(count))
        elif normalized_key == "gentemp":
            overrides["gen-temp"] = f"{temperature:g}"
    return overrides


def uses_lj_pme(mdp_text):
    for line in mdp_text.splitlines():
        key, _, value = line.partition(";")[0].partition("=")
        if _normalize_mdp_key(key) == "vdwtype" and value.strip().lower() == "pme":
            return True
    return False


def require_correct_lj_pme(gmx, mdp_texts, *, lj_pme=None):
    """Refuse GROMACS releases that fail with LJ-PME and free energy.

    Decoupling ethanol in water changes the energy of one frame by 28.8 kJ/mol,
    calculated without free-energy code. 2023.3 and 2024.5 reproduce it. Tested
    releases from 2025.1 to 2026.3 give 75.8 or diverge, and so does 2025.6
    (75.8) although its notes list a fix (issue 5716). 2022.5 gives the right
    energy but crashes at intermediate states.
    """
    if lj_pme is None:
        lj_pme = any(uses_lj_pme(text) for text in mdp_texts)
    if not lj_pme:
        return
    output = run_cmd([gmx, "--version"], stdout=subprocess.PIPE, text=True).stdout
    match = re.search(r"GROMACS version:\s*((\d+)\S*)", output)
    if match is None:
        raise ValueError(f"Could not read the GROMACS version of {gmx}")
    if match[2] not in {"2023", "2024"}:
        raise ValueError(
            f"GROMACS {match[1]} is not reliable for free energies with LJ-PME. "
            "Use GROMACS 2023 or 2024, or a cut-off with DispCorr = EnerPres "
            "(setup_abfe --dispersion correction)"
        )


def _linspace(count):
    if count < 2:
        raise ValueError("Lambda window count must be at least 2")
    return [index / (count - 1) for index in range(count)]


def _validate_lambdas(values, label):
    if len(values) < 2:
        raise ValueError(f"{label} must contain at least 2 values")
    if not all(math.isfinite(value) and 0.0 <= value <= 1.0 for value in values):
        raise ValueError(f"{label} values must be finite and between 0 and 1")
    if any(current > following for current, following in zip(values, values[1:])):
        raise ValueError(f"{label} values must be non-decreasing")
    if values[0] != 0.0 or values[-1] != 1.0:
        raise ValueError(f"{label} must start at 0 and end at 1")
    return [float(value) for value in values]


def build_lambda_schedule(
    mode,
    *,
    windows=12,
    coul_windows=12,
    vdw_windows=12,
    fep_lambdas=None,
    coul_lambdas=None,
    vdw_lambdas=None,
):
    if mode == "transform":
        if coul_lambdas is not None or vdw_lambdas is not None:
            raise ValueError("transform mode only accepts --fep-lambdas")
        values = _validate_lambdas(
            fep_lambdas if fep_lambdas is not None else _linspace(windows),
            "fep lambdas",
        )
        return {"fep": values}

    if fep_lambdas is not None:
        raise ValueError(f"{mode} mode does not accept --fep-lambdas")

    if mode == "charge":
        if vdw_lambdas is not None:
            raise ValueError("charge mode does not accept --vdw-lambdas")
        coul = _validate_lambdas(
            coul_lambdas if coul_lambdas is not None else _linspace(windows),
            "coul lambdas",
        )
        return {"coul": coul, "vdw": [0.0] * len(coul)}

    if mode == "vdw":
        if coul_lambdas is not None:
            raise ValueError("vdw mode does not accept --coul-lambdas")
        vdw = _validate_lambdas(
            vdw_lambdas if vdw_lambdas is not None else _linspace(windows),
            "vdw lambdas",
        )
        return {"coul": [0.0] * len(vdw), "vdw": vdw}

    if mode != "decouple":
        raise ValueError(f"Unsupported FEP mode: {mode}")

    if coul_lambdas is not None or vdw_lambdas is not None:
        if coul_lambdas is None or vdw_lambdas is None:
            raise ValueError(
                "decouple mode requires both --coul-lambdas and --vdw-lambdas"
            )
        coul = _validate_lambdas(coul_lambdas, "coul lambdas")
        vdw = _validate_lambdas(vdw_lambdas, "vdw lambdas")
        if len(coul) != len(vdw):
            raise ValueError("coul and vdw lambda lists must have the same length")
        if any(c < 1.0 and v > 0.0 for c, v in zip(coul, vdw)):
            raise ValueError(
                "Charges must be removed (coul = 1) before vdw lambdas increase"
            )
        return {"coul": coul, "vdw": vdw}

    coul_stage = _linspace(coul_windows)
    vdw_stage = _linspace(vdw_windows)
    return {
        "coul": coul_stage + [1.0] * (vdw_windows - 1),
        "vdw": [0.0] * (coul_windows - 1) + vdw_stage,
    }


def round_schedule(schedule):
    """Apply the MDP precision so that the manifest matches the simulated states."""
    rounded = {
        name: [round(float(value), 6) for value in values]
        for name, values in schedule.items()
    }
    states = list(zip(*rounded.values()))
    if len(set(states)) != len(states):
        raise ValueError("Lambda schedule contains duplicate states")
    return rounded


def format_lambdas(values):
    return " ".join(f"{value:.6f}" for value in values)


def soft_core_mdp_settings(*, coulomb):
    return {
        "sc-alpha": 0.5,
        "sc-power": 1,
        "sc-r-power": 6,
        "sc-sigma": 0.3,
        "sc-coul": "yes" if coulomb else "no",
    }


def _tpr_parameters(gmx, path):
    with tempfile.TemporaryDirectory() as folder:
        mdp = Path(folder) / "parameters.mdp"
        run_cmd(
            [gmx, "dump", "-s", str(path), "-om", str(mdp)], stdout=subprocess.DEVNULL
        )
        return dict(re.findall(r"(?m)^\s*([\w-]+)\s*=\s*(\S+)", mdp.read_text()))


def preparation_hashes(tpr):
    return {
        "tpr_sha256": fingerprint(tpr),
        "grompp_sha256": fingerprint(tpr.with_suffix(".grompp.log")),
    }


def verify_preparation(manifest, directory, index):
    window = manifest["windows"][index]
    if manifest.get("prepared") is not True or not all(
        window.get(key) for key in ("tpr_sha256", "grompp_sha256")
    ):
        raise ValueError(
            f"Unverified preparation in {directory}. Repeat setup with grompp in a new directory"
        )
    if manifest.get("workflow") == "fep-rest":
        verify_plumed(directory.parent, manifest)
    tpr = directory / (manifest["deffnm"] + ".tpr")
    hashes = preparation_hashes(tpr)
    if window["tpr_sha256"] != hashes["tpr_sha256"]:
        raise ValueError(f"TPR changed since setup: {tpr}")
    if window["grompp_sha256"] != hashes["grompp_sha256"]:
        raise ValueError(
            f"Preprocessing log changed since setup: {tpr.with_suffix('.grompp.log')}"
        )


def _window_inputs(manifest, directory, index):
    verify_preparation(manifest, directory, index)
    return {
        "index": index,
        "manifest": hashlib.sha256(
            json.dumps(manifest, sort_keys=True).encode()
        ).hexdigest(),
        "tpr": manifest["windows"][index]["tpr_sha256"],
    }


def _window_outputs(manifest, directory):
    name = manifest["deffnm"]
    samples = "trr" if manifest.get("workflow") == "fep-rest" else "xvg"
    suffixes = ["log", "mdrun.log", samples, "cpt", "edr"]
    return {suffix: fingerprint(directory / f"{name}.{suffix}") for suffix in suffixes}


def record_window(manifest, directory, index, *, pending=False):
    path = directory / (manifest["deffnm"] + ".run.json")
    record = _window_inputs(manifest, directory, index)
    if not pending:
        record["outputs"] = _window_outputs(manifest, directory)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n")
    temporary.replace(path)


def verify_window_record(manifest, directory, index, *, allow_pending=False):
    name = manifest["deffnm"]
    path = directory / f"{name}.run.json"
    if not path.is_file():
        raise ValueError(
            f"Missing run record {path}. Restore the original record. For older "
            "runs use their original release or rerun in a fresh directory."
        )
    record = json.loads(path.read_text())
    outputs = record.pop("outputs", None)
    if record != _window_inputs(manifest, directory, index):
        raise ValueError(f"Window does not match the recorded run: {path}")
    if outputs is None:
        if allow_pending:
            return False
        raise IncompleteRunError(f"Unfinished window: {directory}")
    actual = _window_outputs(manifest, directory)
    for suffix in outputs.keys() | actual.keys():
        if outputs.get(suffix) != actual.get(suffix):
            raise ValueError(f"Changed window output: {directory / name}.{suffix}")
    return True


def verify_fep_window(gmx, directory, deffnm, index, *, allow_partial=False):
    params = _tpr_parameters(gmx, directory / f"{deffnm}.tpr")
    if int(params["init-lambda-state"]) != index:
        raise ValueError(f"Wrong lambda state for window {index} in {directory}")
    stderr = directory / f"{deffnm}.mdrun.log"
    status = verify_mdrun(
        directory / f"{deffnm}.log",
        tpr=params,
        stderr=stderr if stderr.is_file() else None,
        allow_partial=allow_partial,
    )
    if "target_step" not in status:
        raise ValueError(f"Expected dynamics in {directory}")
    return {
        "window": index,
        "init_step": int(params["init-step"]),
        "tinit_ps": float(params["tinit"]),
        "dt_ps": float(params["dt"]),
        "nstdhdl": int(params["nstdhdl"]),
        "nstxout": int(params["nstxout"]),
        **status,
    }


def verify_fep_windows(gmx, base, manifest, *, allow_partial=False):
    recorded = [
        verify_window_record(
            manifest,
            base / window["directory"],
            window["index"],
            allow_pending=allow_partial,
        )
        for window in manifest["windows"]
    ]
    statuses = [
        verify_fep_window(
            gmx,
            base / window["directory"],
            manifest["deffnm"],
            window["index"],
            allow_partial=allow_partial,
        )
        for window in manifest["windows"]
    ]
    for status, complete in zip(statuses, recorded, strict=True):
        if not complete:
            LOGGER.warning(
                "Window %d has no final output checksums. Marking analysis partial.",
                status["window"],
            )
            status["complete"] = False
    interval = "nstxout" if manifest.get("workflow") == "fep-rest" else "nstdhdl"
    for key in ("init_step", "tinit_ps", "dt_ps", interval):
        if any(s[key] != statuses[0][key] for s in statuses[1:]):
            raise ValueError(f"FEP windows differ in {key}")
    ends = {status["last_step"] for status in statuses}
    if len(ends) != 1 and not allow_partial:
        raise IncompleteRunError(
            f"FEP windows ended at different steps: {sorted(ends)}"
        )
    return statuses


def load_fep_manifest(path):
    source = Path(path).expanduser()
    manifest_path = source if source.is_file() else source / FEP_MANIFEST
    if not manifest_path.is_file():
        raise FileNotFoundError(f"FEP manifest not found: {manifest_path}")

    data = json.loads(manifest_path.read_text())
    if data.get("schema_version") != FEP_SCHEMA_VERSION:
        raise ValueError("Unsupported FEP manifest schema")
    windows = data.get("windows")
    if not isinstance(windows, list) or len(windows) < 2:
        raise ValueError("FEP manifest must contain at least 2 windows")
    deffnm = data.get("deffnm")
    if not isinstance(deffnm, str) or not deffnm or Path(deffnm).name != deffnm:
        raise ValueError("FEP manifest contains an invalid deffnm")
    for index, window in enumerate(windows):
        if (
            not isinstance(window, dict)
            or window.get("index") != index
            or not isinstance(window.get("directory"), str)
            or not window["directory"]
            or Path(window["directory"]).name != window["directory"]
        ):
            raise ValueError(
                f"FEP manifest contains an invalid window at index {index}"
            )
    return manifest_path.parent, data


def _leg_sources(base, manifest):
    if not manifest.get("run_id"):
        raise ValueError("Missing RBFE run ID. Repeat setup in a new directory")
    name = manifest["deffnm"] + ".run.json"
    return {
        "run_id": manifest["run_id"],
        "records": [
            fingerprint(base / window["directory"] / name)
            for window in manifest["windows"]
        ],
    }


def _verification_path(result):
    return result.with_name(result.name + ".verified")


def begin_leg_analysis(path, base, manifest, result):
    if not manifest.get("rbfe"):
        return None
    _verification_path(result).unlink(missing_ok=True)
    source = Path(path).expanduser()
    if source.is_dir():
        source /= FEP_MANIFEST
    return {
        "manifest": os.path.relpath(source.resolve(), result.resolve().parent),
        **_leg_sources(base, manifest),
    }


def write_leg_result(path, output, sources):
    text = json.dumps(output, indent=2, allow_nan=False) + "\n"
    path.write_text(text)
    if sources and not output["partial"]:
        record = {**sources, "result": hashlib.sha256(text.encode()).hexdigest()}
        _verification_path(path).write_text(json.dumps(record, indent=2) + "\n")


def verify_leg_result(path, result):
    verification = _verification_path(path)
    if not verification.is_file():
        raise ValueError(f"Unverified RBFE result. Reanalyze the leg: {path}")
    record = json.loads(verification.read_text())
    if record.get("result") != fingerprint(path):
        raise ValueError(f"Changed RBFE result: {path}")
    base, manifest = load_fep_manifest(path.parent / record["manifest"])
    if (
        manifest.get("rbfe") != result["rbfe"]
        or manifest.get("mode") != result["mode"]
        or any(record.get(k) != v for k, v in _leg_sources(base, manifest).items())
    ):
        raise ValueError(f"Stale RBFE result. Reanalyze the leg: {path}")
    for window in manifest["windows"]:
        verify_window_record(manifest, base / window["directory"], window["index"])
    return {window["tpr_sha256"] for window in manifest["windows"]}
