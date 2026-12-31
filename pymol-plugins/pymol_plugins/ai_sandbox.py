"""Extract, validate, and execute code from an AI response."""

from __future__ import annotations

import ast
import re

from pymol import cmd

FORBIDDEN_PYMOL_COMMAND_PREFIXES = ("@", "/")


FORBIDDEN_PYMOL_COMMANDS = {
    "do",
    "embed",
    "python",
    "python end",
    "quit",
    "run",
    "skip",
    "spawn",
    "system",
}


FORBIDDEN_PYTHON_NODES = (
    ast.AsyncFunctionDef,
    ast.AsyncWith,
    ast.ClassDef,
    ast.Delete,
    ast.FunctionDef,
    ast.Global,
    ast.Import,
    ast.ImportFrom,
    ast.Lambda,
    ast.Nonlocal,
    ast.Raise,
    ast.Try,
    ast.With,
)


FORBIDDEN_CMD_METHODS = FORBIDDEN_PYMOL_COMMANDS | {"extend"}


SAFE_BUILTINS = {
    "abs": abs,
    "bool": bool,
    "dict": dict,
    "enumerate": enumerate,
    "float": float,
    "int": int,
    "len": len,
    "list": list,
    "max": max,
    "min": min,
    "print": print,
    "range": range,
    "round": round,
    "set": set,
    "sorted": sorted,
    "str": str,
    "sum": sum,
    "tuple": tuple,
    "zip": zip,
}


def _extract_code(response: str) -> list[tuple[str, str]]:
    """Extract executable code blocks from the AI response."""
    blocks: list[tuple[str, str]] = []
    pattern = re.compile(r"```(pymol|python)\s*\n(.*?)```", re.DOTALL | re.IGNORECASE)

    for match in pattern.finditer(response):
        lang = match.group(1).lower()
        code = match.group(2).strip()
        if code:
            blocks.append((lang, code))

    if blocks:
        return blocks

    stripped = response.strip()
    if stripped and _looks_like_raw_pymol_commands(stripped):
        return [("pymol", stripped)]
    return []


def _has_executable_content(lang: str, code: str) -> bool:
    if lang == "python":
        if not code.strip():
            return False
        try:
            compile(code, "<pymol-ai>", "exec")
        except SyntaxError:
            return False
        return True

    return any(
        line.strip() and not line.strip().startswith("#") for line in code.splitlines()
    )


def _looks_like_raw_pymol_commands(text: str) -> bool:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        return False

    allowed_prefixes = (
        "@",
        "/",
        "run ",
        "python",
        "python end",
        "embed",
        "skip",
    )
    common_commands = {
        "align",
        "bg_color",
        "cartoon",
        "center",
        "color",
        "delete",
        "disable",
        "dist",
        "distance",
        "extract",
        "fetch",
        "hide",
        "label",
        "load",
        "orient",
        "png",
        "ray",
        "remove",
        "rebuild",
        "refresh",
        "reinitialize",
        "select",
        "set",
        "show",
        "spectrum",
        "super",
        "turn",
        "util.cbag",
        "util.cbaw",
        "util.cbao",
        "zoom",
    }

    for line in lines:
        if line.startswith("#"):
            continue
        if line.startswith(allowed_prefixes):
            continue

        first = line.split(maxsplit=1)[0].rstrip(",").lower()
        if first in common_commands:
            continue
        return False

    return True


def _execute_blocks(blocks: list[tuple[str, str]]) -> None:
    """Execute extracted code blocks inside the active PyMOL session."""
    for lang, code in blocks:
        if not _has_executable_content(lang, code):
            continue

        print(f" [ai] Executing ({lang}):\n{code}\n")
        if lang == "python":
            _validate_python_code(code)
            namespace = {"cmd": cmd, "__builtins__": SAFE_BUILTINS}
            exec(compile(code, "<pymol-ai>", "exec"), namespace, namespace)
            continue

        for line in code.splitlines():
            line = line.strip()
            if line and not line.startswith("#"):
                _validate_pymol_command(line)
                cmd.do(line)


# PyMOL evaluates an argument of these commands as a Python expression.
EXPRESSION_COMMANDS = {"alter", "alter_state", "iterate", "iterate_state", "label"}
UNSAFE_EXPRESSION = re.compile(
    r"__|\b(?:eval|exec|open|compile|getattr|globals|locals|vars|import)\b"
)


def _root_name(node: ast.AST) -> str | None:
    while isinstance(node, ast.Attribute):
        node = node.value
    return node.id if isinstance(node, ast.Name) else None


def _validate_python_code(code: str) -> None:
    """Reject Python constructs that can escape the PyMOL command boundary."""
    tree = ast.parse(code, filename="<pymol-ai>", mode="exec")
    for node in ast.walk(tree):
        if isinstance(node, FORBIDDEN_PYTHON_NODES):
            raise RuntimeError(
                f"Unsupported Python syntax in AI response: {type(node).__name__}"
            )
        if isinstance(node, ast.Name) and node.id.startswith("_"):
            raise RuntimeError(f"Private Python name is not allowed: {node.id}")
        if isinstance(node, ast.Attribute) and node.attr.startswith("_"):
            raise RuntimeError(f"Private Python attribute is not allowed: {node.attr}")
        if not isinstance(node, ast.Call):
            continue

        if isinstance(node.func, ast.Name):
            if node.func.id not in SAFE_BUILTINS:
                raise RuntimeError(
                    f"Python call is not allowed in AI response: {node.func.id}"
                )
            continue

        if isinstance(node.func, ast.Attribute):
            root_name = _root_name(node.func)
            method_name = node.func.attr.lower()
            if root_name != "cmd" or method_name in FORBIDDEN_CMD_METHODS:
                raise RuntimeError(
                    f"Python method call is not allowed in AI response: "
                    f"{root_name or '<expression>'}.{node.func.attr}"
                )
            if method_name in EXPRESSION_COMMANDS:
                _validate_expression_call(node)
            continue

        raise RuntimeError("Indirect Python calls are not allowed in AI responses")


def _validate_expression_call(call: ast.Call) -> None:
    for node in ast.walk(call):
        if isinstance(node, ast.Constant) and UNSAFE_EXPRESSION.search(str(node.value)):
            raise RuntimeError("Unsafe expression in AI response")


def _validate_pymol_command(line: str) -> None:
    stripped = line.strip()
    if not stripped or stripped.startswith("#"):
        return

    if ";" in stripped:
        raise RuntimeError("Multiple PyMOL commands on one line are not allowed")

    normalized = stripped.lower()
    if stripped.startswith(FORBIDDEN_PYMOL_COMMAND_PREFIXES):
        raise RuntimeError(f"Unsupported PyMOL command prefix in line: {line}")

    command = stripped.split(maxsplit=1)[0].rstrip(",").lower()
    if normalized in FORBIDDEN_PYMOL_COMMANDS or command in FORBIDDEN_PYMOL_COMMANDS:
        raise RuntimeError(f"Unsafe PyMOL command is not allowed: {command}")
    if command in EXPRESSION_COMMANDS and UNSAFE_EXPRESSION.search(stripped):
        raise RuntimeError(f"Unsafe expression is not allowed: {line}")
    if command in cmd.keyword:
        return

    raise RuntimeError(
        f"Unknown or unsupported PyMOL command: {command!r} in line: {line}"
    )
