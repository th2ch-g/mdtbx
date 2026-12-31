"""Parse GROMACS mdrun logs."""

import math
import re
from pathlib import Path

from ..logger import generate_logger

LOGGER = generate_logger(__name__)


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
