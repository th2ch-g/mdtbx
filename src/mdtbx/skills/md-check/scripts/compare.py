"""List every run parameter that differs between TPR files.

Windows of one calculation must differ only in what defines them, for example
init-lambda-state, ref-t, or a pull reference. Exits with 1 on anything else.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from facts import read_run_parameters  # noqa: E402

# Random numbers, the starting point, and the pair-list radius that grompp derives
# from the tolerance differ without changing the ensemble.
IGNORED = {"ld-seed", "init-step", "rlist"}
# grompp sets these from another parameter.
DERIVED = {"ensemble-temperature": "ref-t"}


def differences(parameters):
    """Return {name: [value per file]} for parameters that are not all equal."""
    names = sorted(set().union(*parameters))
    rows = {name: [item.get(name) for item in parameters] for name in names}
    return {
        name: values
        for name, values in rows.items()
        if any(value != values[0] for value in values[1:])
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tpr", nargs="+")
    parser.add_argument(
        "--expect", nargs="+", default=[], help="parameters that must differ"
    )
    parser.add_argument("--gmx", default="gmx")
    args = parser.parse_args(argv)
    if len(args.tpr) < 2:
        parser.error("give at least two TPR files")
    parameters = []
    for path in args.tpr:
        result = subprocess.run(
            [args.gmx, "dump", "-s", path], capture_output=True, text=True
        )
        if result.returncode:
            sys.exit(f"gmx dump failed for {path}:\n{result.stderr[-2000:]}")
        found = read_run_parameters(result.stdout)
        if not found:
            sys.exit(f"No run parameters found in {path}")
        parameters.append(found)
    found = differences(parameters)
    derived = {name for name, source in DERIVED.items() if source in args.expect}
    unexpected = sorted(set(found) - set(args.expect) - IGNORED - derived)
    missing = sorted(set(args.expect) - set(found))
    print(
        json.dumps(
            {
                "files": args.tpr,
                "differences": found,
                "unexpected": unexpected,
                "expected_but_equal": missing,
            },
            indent=2,
        )
    )
    return 1 if unexpected or missing else 0


if __name__ == "__main__":
    sys.exit(main())
