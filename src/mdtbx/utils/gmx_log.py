"""Parse GROMACS mdrun logs."""

import math
import re
from pathlib import Path

from ..logger import generate_logger

LOGGER = generate_logger(__name__)


def mdrun_diagnostics(text, mdrun_log=None):
    # Infinite reaction-field permittivity is a valid input parameter.
    diagnostics = [re.sub(r"(?m)^[ \t]*epsilon-rf\s*=.*$", "", text)]
    if mdrun_log:
        diagnostics.append(Path(mdrun_log).read_text(errors="replace"))
    diagnostics = [
        re.sub(r"(?m)^[ \t]*GROMACS reminds you:.*$", "", log) for log in diagnostics
    ]
    steps = re.findall(r"^\s+Step\s+Time\s*\n\s*(\d+)\s+(\S+)", text, re.MULTILINE)
    version = re.search(r"GROMACS version:\s+(\S+)", text)
    force = re.search(r"Maximum force\s*=\s*(\S+)", text)
    restart = text.rpartition("Reading checkpoint file")[2]
    checkpoint = re.search(r"(?m)^\s*step:\s*(\d+)", restart)
    override = re.search(r"Overriding nsteps .*?:\s*(-?\d+)\s+steps?", restart)
    result = {
        "finished": "Finished mdrun" in restart,
        "version": version[1] if version else None,
        "last_step": int(steps[-1][0]) if steps else None,
        "last_ps": float(steps[-1][1]) if steps else None,
        "lincs_warnings": max(log.count("LINCS WARNING") for log in diagnostics),
        "constraint_failures": max(
            log.count("constraint failure")
            + len(re.findall(r"can ?not be settled", log, re.I))
            for log in diagnostics
        ),
        "not_finite": any(
            re.search(
                r"not finite|(?:^|\s)[+-]?(?:nan|inf(?:inity)?)(?=\s|$)", log, re.I
            )
            for log in diagnostics
        ),
    }
    if override:
        result["override_steps"] = int(override[1])
        if checkpoint:
            result["restart_step"] = int(checkpoint[1])
    if force:
        result["maximum_force"] = float(force[1])
    return result


class IncompleteRunError(RuntimeError):
    """The engine stopped before the requested endpoint."""


def target_step(params, log):
    initial = int(params.get("init-step", 0))
    total = initial + int(params["nsteps"])
    override = log.get("override_steps")
    if override is not None and override >= 0:
        total = max(total, log.get("restart_step", initial) + override)
    return total


def verify_mdrun(path, *, stderr=None, allow_partial=False, tpr=None):
    path = Path(path)
    if not path.is_file():
        raise IncompleteRunError(f"Missing mdrun log: {path}")
    text = path.read_text(errors="replace")
    log = mdrun_diagnostics(text, stderr)
    if log["not_finite"] or log["lincs_warnings"] or log["constraint_failures"]:
        raise RuntimeError(f"Numerical warning in {path}")
    header = text.partition("Input Parameters:")[2].partition("\n\n")[0]
    params = dict(re.findall(r"(?m)^\s*([\w-]+)\s*=\s*(\S+)", header))
    if not params.get("integrator") or "nsteps" not in params:
        raise IncompleteRunError(f"Missing run parameters in {path}")
    if params["integrator"] in {"steep", "cg", "l-bfgs"}:
        force = log.get("maximum_force")
        limit = float(params["emtol"])
        energy = re.search(r"Potential Energy\s*=\s*(\S+)", text)
        if (
            not log["finished"]
            or not energy
            or not math.isfinite(float(energy[1]))
            or force is None
            or not math.isfinite(force)
            or not 0 <= force <= limit
        ):
            raise RuntimeError(
                f"Minimization did not converge in {path}: Fmax={force}, emtol={limit}"
            )
        return {"maximum_force_kj_mol_nm": force}
    if tpr is not None:
        for key in ("integrator", "init-step", "dt", "init-lambda-state"):
            if key in tpr and params.get(key) != tpr[key]:
                raise RuntimeError(f"TPR and log differ in {key}: {path}")
        params = tpr
    initial = int(params.get("init-step", 0))
    target = target_step(params, log)
    actual = log["last_step"]
    if actual is None:
        raise IncompleteRunError(f"No final step found in {path}")
    complete = (
        log["finished"]
        and actual == target
        and target >= initial
        and log.get("override_steps") != -1
    )
    if not complete and not allow_partial:
        raise IncompleteRunError(
            f"Incomplete run in {path}: expected step {target}, last step {actual}"
        )
    return {
        "target_step": target,
        "last_step": actual,
        "log_finished": log["finished"],
        "complete": complete,
    }


def _value_after_colon(line: str) -> str | None:
    _, separator, value = line.partition(":")
    value = value.strip()
    return value if separator and value else None


def parse_log_file(log_path: str | Path) -> dict[str, str | float | None] | None:
    data: dict[str, str | float | None] = {
        "cmd": "N/A",
        "version": "N/A",
        "executable": "N/A",
        "hostname": "N/A",
        "n_GPU": "N/A",
        "GPU_info": "N/A",
        "CPU_info": "N/A",
        "performance": None,
    }

    try:
        with Path(log_path).open(errors="replace") as f:
            lines = f.readlines()
    except OSError as exc:
        LOGGER.error("Error reading %s: %s", log_path, exc)
        return None

    for i, line in enumerate(lines):
        if "Command line" in line and i + 1 < len(lines):
            cmd_full = lines[i + 1].strip()
            cmd_normalized = re.sub(r"(?:^|\s)-deffnm(?:\s+\S+|=\S+)", " ", cmd_full)
            data["cmd"] = " ".join(cmd_normalized.split()) or "N/A"
        elif "GROMACS version:" in line:
            data["version"] = _value_after_colon(line) or "N/A"
        elif "Executable:" in line:
            data["executable"] = _value_after_colon(line) or "N/A"
        elif "Hardware detected on host" in line:
            match = re.search(r"Hardware detected on host\s+([^:\s]+)", line)
            if match:
                data["hostname"] = match.group(1)
        elif "GPU info:" in line:
            gpu_block = lines[i + 1 : i + 12]
            gpu_descriptions = []
            for gpu_line in gpu_block:
                if "CPU info:" in gpu_line:
                    break
                count_match = re.search(r"Number of GPUs detected:\s*(\d+)", gpu_line)
                if count_match:
                    data["n_GPU"] = count_match.group(1)
                if re.match(r"\s*GPU\s+\d+\s*:", gpu_line):
                    gpu_descriptions.append(gpu_line.strip())
            if gpu_descriptions:
                data["GPU_info"] = "; ".join(gpu_descriptions)
        elif "CPU info:" in line:
            cpu_block = lines[i + 1 : i + 20]
            for cpu_line in cpu_block:
                if "Command line" in cpu_line:
                    break
                if "Model name:" in cpu_line:
                    data["CPU_info"] = _value_after_colon(cpu_line) or "N/A"
                    break
        elif "Performance:" in line:
            match = re.search(r"Performance:\s+(\S+)", line)
            if not match:
                continue
            try:
                performance = float(match.group(1))
            except ValueError:
                LOGGER.warning(
                    "Ignoring malformed performance value in %s: %s",
                    log_path,
                    match.group(1),
                )
                continue
            if math.isfinite(performance) and performance >= 0:
                data["performance"] = performance
            else:
                LOGGER.warning(
                    "Ignoring non-finite or negative performance in %s: %s",
                    log_path,
                    match.group(1),
                )

    return data
