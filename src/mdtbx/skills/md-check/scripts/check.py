"""Compare an approved protocol with what was actually built, run, or measured.

  check.py approve  protocol.yaml
  check.py evidence protocol.yaml ID --facts FILE --actual VALUE --command CMD --file FILE
  check.py decide   protocol.yaml ID --facts FILE --actual VALUE --reason TEXT
  check.py run      protocol.yaml --stage STAGE --facts facts.json

Run `approve` and `decide` only after the user has answered. Any difference
stops the workflow, apart from the printed precision of real values.
"""

import argparse
import copy
import datetime
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import yaml
from mdtbx.utils.analysis_history import analysis_parents
from mdtbx.utils.paths import fingerprint
from mdtbx.utils.gmx_log import target_step

STAGES = ("setup", "run", "analysis")
PHASES = ("minimization", "equilibration", "production")
SOURCES = {"user", "default", "agent"}
RESOLVED = {"match", "accepted"}
# gmx dump prints six significant digits.
PRINTED_PRECISION = 1e-5


class ProtocolError(ValueError):
    pass


def load_protocol(path):
    protocol = yaml.safe_load(Path(path).read_text())
    items = protocol.get("items") if isinstance(protocol, dict) else None
    if not isinstance(items, list) or not items:
        raise ProtocolError("protocol has no items")
    seen = set()
    for item in items:
        if not isinstance(item, dict):
            raise ProtocolError("each protocol item must be a mapping")
        name = item.get("id")
        if (
            not isinstance(name, str)
            or not name
            or name in seen
            or name.startswith("fixed/")
        ):
            raise ProtocolError(f"missing, repeated, or reserved id: {name}")
        seen.add(name)
        if item.get("stage") not in STAGES:
            raise ProtocolError(f"{name}: stage must be one of {STAGES}")
        if "phase" in item and (item["stage"] != "run" or item["phase"] not in PHASES):
            raise ProtocolError(
                f"{name}: phase is only for run items and must be one of {PHASES}"
            )
        if item.get("source") not in SOURCES:
            raise ProtocolError(f"{name}: source must be one of {sorted(SOURCES)}")
        if "expected" not in item:
            raise ProtocolError(f"{name}: expected is missing")
        expected = item["expected"]
        if isinstance(expected, dict) and expected.keys() & {"min", "max"}:
            if not set(expected) <= {"min", "max"} or not all(
                map(_is_number, expected.values())
            ):
                raise ProtocolError(
                    f"{name}: min and max must be finite numbers (use 1.0e-3 for 0.001)"
                )
            if expected.get("min", -math.inf) > expected.get("max", math.inf):
                raise ProtocolError(f"{name}: min exceeds max")
        check = item.get("check")
        if check != "user" and not (
            isinstance(check, dict)
            and len(check) == 1
            and set(check) <= {"code", "agent"}
            and all(check.values())
        ):
            raise ProtocolError(
                f"{name}: check must be 'user', {{code: PATH}} or {{agent: METHOD}}"
            )
    return protocol


def _record_path(protocol_path):
    return Path(protocol_path).with_suffix(".record.json")


def load_record(protocol_path):
    path = _record_path(protocol_path)
    if path.exists():
        return json.loads(path.read_text())
    return {"approvals": [], "evidence": {}, "decisions": {}}


def save_record(protocol_path, record):
    path = _record_path(protocol_path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    temporary.replace(path)


def _items_hash(items):
    text = json.dumps(items, sort_keys=True, default=str, ensure_ascii=False)
    return hashlib.sha256(text.encode()).hexdigest()


def approval_problem(protocol, record):
    if not record["approvals"]:
        return "the protocol has not been approved"
    approved = record["approvals"][-1]
    if approved["sha256"] == _items_hash(protocol["items"]):
        return None
    before = {item["id"]: item for item in approved["items"]}
    now = {item["id"]: item for item in json.loads(_as_json(protocol["items"]))}
    changed = sorted(
        str(name)
        for name in before.keys() | now.keys()
        if before.get(name) != now.get(name)
    )
    return f"changed since the approval: {', '.join(changed)}"


def _as_json(value):
    return json.dumps(value, default=str, ensure_ascii=False)


def lookup(facts, path):
    if ion := re.fullmatch(r"system/ions/[^/()]+(\([+-]\d+(?:\.\d+)?\))", str(path)):
        ions = lookup(facts, "system/ions")
        if isinstance(ions, dict):
            label = path.split("/")[-1]
            if label not in ions and not any(key.endswith(ion[1]) for key in ions):
                return 0
            return ions.get(label)
    value = facts
    for part in str(path).split("/"):
        if isinstance(value, dict) and part in value:
            value = value[part]
        elif isinstance(value, list) and part.isdigit() and int(part) < len(value):
            value = value[int(part)]
        else:
            return None
    return value


def agrees(expected, actual):
    if isinstance(expected, dict) and expected and set(expected) <= {"min", "max"}:
        return (
            _is_number(actual)
            and expected.get("min", -math.inf) <= actual
            and actual <= expected.get("max", math.inf)
        )
    if type(expected) is int and type(actual) is int:
        # Counts and step numbers are exact; only printed reals need a tolerance.
        return expected == actual
    if _is_number(expected) and _is_number(actual):
        return math.isclose(expected, actual, rel_tol=PRINTED_PRECISION, abs_tol=0)
    if isinstance(expected, list) and isinstance(actual, list):
        return len(expected) == len(actual) and all(map(agrees, expected, actual))
    if isinstance(expected, dict) and isinstance(actual, dict):
        return expected.keys() == actual.keys() and all(
            agrees(value, actual[key]) for key, value in expected.items()
        )
    if isinstance(expected, str) and isinstance(actual, str):
        return expected.strip().lower() == actual.strip().lower()
    return type(expected) is type(actual) and expected == actual


def _is_number(value):
    return (
        isinstance(value, int | float)
        and not isinstance(value, bool)
        and math.isfinite(value)
    )


def fixed_checks(stage, facts):
    """Yield the checks every calculation needs: (id, expected, actual)."""
    if "runner_errors" in facts:
        yield "runner-files", [], facts["runner_errors"]
    if stage == "setup" or stage == "run" and "grompp" in facts:
        for kind in ("errors", "warnings"):
            yield f"grompp-{kind}", [], lookup(facts, f"grompp/{kind}")
    if stage == "setup":
        charge = lookup(facts, "system/charge")
        yield "charge", 0, None if charge is None else _snap(charge)
        unknown = lookup(facts, "system/leaflets/unknown")
        if unknown:
            yield "leaflets", "every lipid assigned", unknown
    elif stage == "run":
        parameters = facts.get("mdp") or {}
        for key, value in (lookup(facts, "log/parameters") or {}).items():
            if key in parameters:
                yield f"log-{key}", parameters[key], value
        for term, stats in (facts.get("energy") or {}).items():
            if stats is not None:
                yield f"finite-{term}", True, _is_number(stats.get("average"))
        minimization = str(parameters.get("integrator")) in {"steep", "cg", "l-bfgs"}
        yield "finished", True, lookup(facts, "log/finished")
        yield "finite", False, lookup(facts, "log/not_finite")
        yield "lincs-warnings", 0, lookup(facts, "log/lincs_warnings")
        if failures := lookup(facts, "log/constraint_failures"):
            yield "constraint-failures", 0, failures
        if minimization:
            yield (
                "maximum-force",
                {"max": parameters.get("emtol", 0)},
                lookup(facts, "log/maximum_force"),
            )
        else:
            total = (
                target_step(parameters, facts.get("log") or {})
                if "nsteps" in parameters
                else None
            )
            yield "last-step", total, lookup(facts, "log/last_step")
            if total is not None and "dt" in parameters:
                initial = parameters.get("init-step", 0)
                stride = parameters.get("nstenergy", 1)
                first = (
                    min(initial + (-initial % stride), total) if stride > 0 else total
                )
                start = parameters.get("tinit", 0) + first * parameters["dt"]
                end = parameters.get("tinit", 0) + total * parameters["dt"]
                yield "last-ps", end, lookup(facts, "log/last_ps")
                if "energy" in facts:
                    yield (
                        "energy-first-ps",
                        start,
                        lookup(facts, "energy_times/first_ps"),
                    )
                    yield "energy-last-ps", end, lookup(facts, "energy_times/last_ps")
    else:
        for name in ("repeated_or_backward", "gaps"):
            yield f"trajectory-{name}", 0, lookup(facts, f"trajectory/{name}")
        if lookup(facts, "trajectory/interval_ps") is not None:
            yield (
                "trajectory-short_intervals",
                0,
                lookup(facts, "trajectory/short_intervals"),
            )


def _snap(charge):
    """Drop the rounding noise of summed partial charges, but nothing larger."""
    nearest = round(charge)
    return nearest if abs(charge - nearest) < 1e-3 else charge


def stale_sources(sources):
    stale = []
    for source in sources:
        path = Path(source["path"])
        if not path.exists() or fingerprint(path) != source["fingerprint"]:
            stale.append(str(path))
    return stale


def _judge(name, expected, actual, record, *, allow_exception=True):
    if actual is None or expected is None:
        status = "unverified"
    elif name in {"fixed/last-ps", "fixed/energy-first-ps", "fixed/energy-last-ps"}:
        # mdrun prints five decimals and gmx check prints three.
        precision = 0.000005 if name == "fixed/last-ps" else 0.0005
        status = (
            "match"
            if _is_number(actual) and abs(actual - expected) <= precision
            else "mismatch"
        )
    else:
        status = "match" if agrees(expected, actual) else "mismatch"
    decision = record["decisions"].get(name)
    if (
        status == "mismatch"
        and allow_exception
        and decision
        and decision["expected"] == json.loads(_as_json(expected))
        and decision["actual"] == json.loads(_as_json(actual))
    ):
        status = "accepted"
    return status


def _scope(protocol, record, stage, facts, phase):
    if stage != "run":
        if phase is not None:
            raise ProtocolError("--phase applies only to run items")
        return record.setdefault("stages", {}).setdefault(
            _items_hash([stage, facts]),
            {"stage": stage, "evidence": {}, "decisions": {}},
        )
    if phase is None and (
        any("phase" in item for item in protocol["items"])
        or (facts.get("tpr_sha256") and not facts.get("runner_phase"))
    ):
        raise ProtocolError("specify --phase for this protocol")
    if phase and facts.get("runner_phase", phase) != phase:
        raise ProtocolError(f"Runner stage is {facts['runner_phase']}, not {phase}")
    integrator = lookup(facts, "mdp/integrator")
    if phase and integrator:
        minimizing = integrator in {"steep", "cg", "l-bfgs"}
        if minimizing != (phase == "minimization"):
            raise ProtocolError(f"{phase} is incompatible with integrator {integrator}")
    key = _items_hash([phase, facts])
    return record.setdefault("runs", {}).setdefault(
        key, {"phase": phase, "evidence": {}, "decisions": {}}
    )


def _forget_runs(record, identity):
    runs = record.get("verified_runs", {})
    for key in list(runs):
        if runs[key]["system"] == identity:
            del runs[key]


def _record_run(record, facts, scope, passed):
    runs = record.setdefault("verified_runs", {})
    key = facts["tpr_sha256"]
    runs.pop(key, None)
    if not passed:
        return
    identity = lookup(facts, "system/atom_identity")
    sources = list(facts.get("sources", []))
    sources.extend(record.get("verified_setups", {}).get(identity, []))
    for evidence in scope["evidence"].values():
        sources.extend(evidence["files"])
    if "runner_trajectories" in facts:
        sources.extend(facts["runner_trajectories"])
        trajectories = [s["fingerprint"] for s in facts["runner_trajectories"]]
    elif facts.get("trajectory_sha256"):
        trajectories = [facts["trajectory_sha256"]]
    else:
        trajectories = []
    runs[key] = {
        "system": identity,
        "sources": sources,
        "trajectories": trajectories,
        "phase": facts.get("runner_phase") or scope.get("phase"),
        "atoms": lookup(facts, "system/atoms"),
    }


def evaluate(protocol, record, stage, facts, phase=None):
    rows = []
    stale = stale_sources(facts.get("sources", []))
    if stage == "analysis" and any(
        item["stage"] != "analysis" for item in protocol["items"]
    ):
        runs = {
            key: run
            for key, run in record.get("verified_runs", {}).items()
            if run.get("phase") == facts.get("analysis_phase", "production")
        }
        try:
            parents = analysis_parents(facts, runs)
        except ValueError as error:
            raise ProtocolError(str(error)) from error
        systems = {runs[key]["system"] for key in parents}
        for key in parents:
            stale.extend(stale_sources(runs[key]["sources"]))
        rows.append(
            (
                "fixed/analysis-parents",
                "code",
                True,
                bool(parents) and len(systems) == 1 and None not in systems,
                "fixed",
            )
        )
    if stage == "run" and any(item["stage"] == "setup" for item in protocol["items"]):
        identity = lookup(facts, "system/atom_identity")
        verified = record.get("verified_setups", {})
        stale.extend(stale_sources(verified.get(identity, [])))
        rows.append(
            (
                "fixed/setup-system",
                "code",
                True,
                identity in verified if identity and verified else None,
                "fixed",
            )
        )
    record = _scope(protocol, record, stage, facts, phase)
    for name, expected, actual in fixed_checks(stage, facts):
        name = f"fixed/{name}"
        rows.append((name, "code", expected, actual, "fixed"))
    for item in protocol["items"]:
        if item["stage"] != stage or ("phase" in item and item["phase"] != phase):
            continue
        check, name = item["check"], item["id"]
        actual, how = None, "user"
        if check == "user":
            decision = record["decisions"].get(name)
            actual = decision["actual"] if decision else None
        elif "code" in check:
            path = check["code"]
            if stage == "run" and path == "mdp/time_ns":
                path = "log/time_ns"
            how, actual = "code", lookup(facts, path)
        else:
            how = "agent"
            evidence = record["evidence"].get(name)
            if evidence and not stale_sources(evidence["files"]):
                actual = evidence["actual"]
        rows.append((name, how, item["expected"], actual, item["source"]))
    results = [
        {
            "id": name,
            "checked_by": how,
            "source": source,
            "expected": expected,
            "actual": actual,
            "status": _judge(
                name,
                expected,
                actual,
                record,
                allow_exception=how != "user"
                and name
                not in {
                    "fixed/setup-system",
                    "fixed/runner-files",
                    "fixed/analysis-parents",
                },
            ),
        }
        for name, how, expected, actual, source in rows
    ]
    return results, stale


def report(results):
    lines = [
        "| status | item | expected | actual | checked by | chosen by |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    order = {"mismatch": 0, "unverified": 1, "accepted": 2, "match": 3}
    for row in sorted(results, key=lambda item: order[item["status"]]):
        cells = [
            row["status"],
            row["id"],
            _as_json(row["expected"]),
            "—" if row["actual"] is None else _as_json(row["actual"]),
            row["checked_by"],
            row["source"],
        ]
        lines.append(
            "| " + " | ".join(cell.replace("|", "\\|") for cell in cells) + " |"
        )
    return "\n".join(lines)


def show(results):
    """Print a coloured table on a terminal and Markdown elsewhere."""
    from rich.box import ROUNDED
    from rich.console import Console
    from rich.table import Table
    from rich.text import Text

    console = Console()
    if not console.is_terminal:
        print(report(results))
        return
    styles = {
        "mismatch": ("✖", "bold red"),
        "unverified": ("?", "bold yellow"),
        "accepted": ("◆", "cyan"),
        "match": ("✔", "green"),
    }
    table = Table(box=ROUNDED, header_style="bold")
    for name in ("status", "item", "expected", "actual", "checked by", "chosen by"):
        table.add_column(name, overflow="fold")
    order = list(styles)
    for row in sorted(results, key=lambda item: order.index(item["status"])):
        symbol, style = styles[row["status"]]
        table.add_row(
            Text(f"{symbol} {row['status']}", style=style),
            *(
                Text(text)
                for text in (
                    row["id"],
                    _as_json(row["expected"]),
                    "—" if row["actual"] is None else _as_json(row["actual"]),
                    row["checked_by"],
                    row["source"],
                )
            ),
        )
    console.print(table)


def _expected_of(protocol, name):
    for item in protocol["items"]:
        if item["id"] == name:
            return item["expected"]
    return None


def _today():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="action", required=True)
    for action in ("approve", "evidence", "decide", "run"):
        command = commands.add_parser(action)
        command.add_argument("protocol")
        if action in {"evidence", "decide"}:
            command.add_argument("id")
            command.add_argument("--actual", help="value as YAML", required=True)
        if action == "evidence":
            command.add_argument("--command", required=True)
            command.add_argument("--file", action="append", required=True)
        if action == "decide":
            command.add_argument("--reason", required=True)
            command.add_argument(
                "--expected", help="as YAML; needed for a fixed/ check"
            )
        if action != "approve":
            command.add_argument(
                "--phase", choices=PHASES, help="Which part of the run to check"
            )
            command.add_argument("--facts", required=True)
        if action == "run":
            command.add_argument("--stage", choices=STAGES, required=True)
            command.add_argument("-o", "--output", help="write the results as JSON")
    args = parser.parse_args(argv)

    protocol = load_protocol(args.protocol)
    record = load_record(args.protocol)
    if args.action == "approve":
        if record["approvals"] and approval_problem(protocol, record):
            previous = record["approvals"][-1]
            before = {item["id"]: _items_hash(item) for item in previous["items"]}
            unchanged = {
                item["id"]
                for item in protocol["items"]
                if before.get(item["id"]) == _items_hash(item)
            }
            for key in ("evidence", "decisions", "runs", "stages"):
                if record.get(key):
                    previous[key] = copy.deepcopy(record[key])
            record.pop("verified_setups", None)
            record.pop("verified_runs", None)
            for scope in [
                record,
                *record.get("runs", {}).values(),
                *record.get("stages", {}).values(),
            ]:
                for key in ("evidence", "decisions"):
                    scope[key] = {k: v for k, v in scope[key].items() if k in unchanged}
        record["approvals"].append(
            {
                "date": _today(),
                "sha256": _items_hash(protocol["items"]),
                "items": json.loads(_as_json(protocol["items"])),
            }
        )
        save_record(args.protocol, record)
        print(f"Recorded the approval of {len(protocol['items'])} items")
        return 0
    if args.action in {"evidence", "decide"}:
        problem = approval_problem(protocol, record)
        if problem:
            raise ProtocolError(problem)
        fixed = args.id.startswith("fixed/")
        item = next((i for i in protocol["items"] if i["id"] == args.id), None)
        if not fixed and item is None:
            raise ProtocolError(f"unknown item: {args.id}")
        facts = json.loads(Path(args.facts).read_text())
        if stale_sources(facts.get("sources", [])):
            raise ProtocolError("facts have changed or missing sources")
        if fixed:
            stage = (
                "run"
                if args.phase or "log" in facts
                else "analysis"
                if "trajectory" in facts
                else "setup"
            )
            if (
                args.id
                not in {f"fixed/{name}" for name, _, _ in fixed_checks(stage, facts)}
                or args.id == "fixed/runner-files"
            ):
                raise ProtocolError(f"unknown or non-waivable check: {args.id}")
        else:
            stage = item["stage"]
            if "phase" in item and item["phase"] != args.phase:
                raise ProtocolError(f"{args.id} belongs to phase {item['phase']}")
        scope = _scope(protocol, record, stage, facts, args.phase)
        if stage == "setup":
            record.get("verified_setups", {}).pop(
                lookup(facts, "system/atom_identity"), None
            )
            _forget_runs(record, lookup(facts, "system/atom_identity"))
        if stage == "run":
            record.get("verified_runs", {}).pop(facts.get("tpr_sha256"), None)
        entry = {"date": _today(), "actual": yaml.safe_load(args.actual)}
        if args.action == "evidence":
            if fixed:
                raise ProtocolError("fixed checks take their values from facts")
            entry["command"] = args.command
            entry["files"] = [
                {"path": str(Path(path).resolve()), "fingerprint": fingerprint(path)}
                for path in args.file
            ]
            scope["evidence"][args.id] = entry
        else:
            if fixed and args.expected is None:
                raise ProtocolError("--expected is required for a fixed/ check")
            entry["reason"] = args.reason
            entry["expected"] = (
                yaml.safe_load(args.expected)
                if fixed
                else json.loads(_as_json(_expected_of(protocol, args.id)))
            )
            scope["decisions"][args.id] = entry
        save_record(args.protocol, record)
        print(f"Recorded {args.action} for {args.id}")
        return 0

    problem = approval_problem(protocol, record)
    if problem:
        print(f"STOP: {problem}")
        return 1
    facts = json.loads(Path(args.facts).read_text())
    results, stale = evaluate(protocol, record, args.stage, facts, args.phase)
    if args.stage == "run":
        excluded = [
            item["id"]
            for item in protocol["items"]
            if item["stage"] == "run" and item.get("phase", args.phase) != args.phase
        ]
        if excluded:
            print(f"Outside {args.phase}: {', '.join(excluded)}")
    show(results)
    open_items = [row["id"] for row in results if row["status"] not in RESOLVED]
    if args.stage == "setup":
        identity = lookup(facts, "system/atom_identity")
        verified = record.setdefault("verified_setups", {})
        if identity:
            verified.pop(identity, None)
            if stale or open_items:
                _forget_runs(record, identity)
            if not stale and not open_items:
                scope = _scope(protocol, record, "setup", facts, None)
                verified[identity] = list(facts.get("sources", []))
                for evidence in scope["evidence"].values():
                    verified[identity].extend(evidence["files"])
        save_record(args.protocol, record)
    if args.stage == "run" and facts.get("tpr_sha256"):
        scope = _scope(protocol, record, "run", facts, args.phase)
        _record_run(record, facts, scope, not stale and not open_items)
        save_record(args.protocol, record)
    if args.output:
        payload = {"stage": args.stage, "results": results, "stale": stale}
        if args.phase:
            payload["phase"] = args.phase
        Path(args.output).write_text(
            json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
        )
    if stale:
        print(f"\nSTOP: changed or missing since facts were read: {', '.join(stale)}")
        return 1
    if open_items:
        print(f"\nSTOP: ask the user about: {', '.join(open_items)}")
        return 1
    print("\nAll items are resolved")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ProtocolError, OSError, json.JSONDecodeError, yaml.YAMLError) as error:
        sys.exit(f"error: {error}")
