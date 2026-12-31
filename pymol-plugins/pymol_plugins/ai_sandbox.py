"""Extract, validate, and execute code from an AI response.

A response can be steered by the content of a loaded structure, so only listed
commands run and their arguments are checked at the time of the call.
"""

from __future__ import annotations

import ast
import inspect
import os
import re

from pymol import cmd, parsing, setting

ALLOWED_COMMANDS = frozenset(
    """
    align alignto angle bg_color cartoon cealign center centerofmass clip color
    copy count_atoms count_states create deselect dihedral disable dist distance
    enable extra_fit extract fab fetch fit frame full_screen get_angle get_area
    get_chains get_dihedral get_distance get_extent get_names get_object_list
    get_position get_view group h_add hide indicate intra_fit isomesh isosurface
    label load load_traj mview orient origin png pseudoatom ramp_new
    ray rebuild recolor refresh remove rename reset rms rms_cur rotate save scene
    select set set_bond set_color set_name set_view show show_as smooth spectrum
    split_chains split_states super symexp translate turn ungroup unset unset_bond
    util.cba util.cbab util.cbac util.cbag util.cbak util.cbam util.cbao util.cbap
    util.cbas util.cbaw util.cbay util.cbc util.chainbow util.cnc util.rainbow
    util.ss viewport zoom delete dss flag alter alter_state iterate iterate_state
    addace addnme cgo_arrow color_baker color_plddt comangle comdihedral comdist
    find_ssbond ls_res rename_atomname_renumber select_ion select_lipid select_nonh
    select_protein select_water super_all cuemol_style molstar_style chimerax_style
    blender_style
    """.split()
)
SPECTRUM_PROPERTIES = {"b", "count", "pc", "q", "rainbow", "resi", "ss", "vdw"}
READ_SUFFIXES = (
    *(".pdb", ".ent", ".cif", ".mmcif", ".bcif", ".mol", ".mol2", ".sdf", ".gro"),
    *(".pqr", ".xyz", ".ccp4", ".mrc", ".map", ".dx", ".xtc", ".trr", ".dcd"),
)
WRITE_SUFFIXES = {
    "png": (".png",),
    "save": (".png", ".pdb", ".cif", ".sdf", ".mol2", ".fasta"),
}
# PyMOL evaluates these arguments as Python with the builtins still reachable
# through attributes.
EVALUATED_ARGUMENTS = {
    "load_traj": ("shift",),
    "origin": ("position",),
    "pseudoatom": ("pos",),
    "ramp_new": ("range", "color"),
    "rotate": ("axis", "origin"),
    "set": ("value",),
    "set_bond": ("value",),
    "set_color": ("rgb",),
    "set_view": ("view",),
    "translate": ("vector",),
    "viewport": ("width", "height"),
}
LITERAL_NODES = (
    *(ast.Expression, ast.Constant, ast.Name, ast.List, ast.Tuple, ast.Load),
    *(ast.UnaryOp, ast.UAdd, ast.USub),
)
FORBIDDEN_SETTINGS = ("fetch_", "ray_default_renderer")
STYLE_FILE_ARGUMENTS = {"data", "filename", "params"}
STYLE_ACTIONS = {"gui", "png", "ray"}
EXPRESSION_COMMANDS = {"alter", "alter_state", "iterate", "iterate_state", "label"}
WRITABLE_ATOM_PROPERTIES = {
    *("alt", "b", "chain", "color", "elem", "formal_charge", "name", "partial_charge"),
    *("q", "resi", "resn", "resv", "segi", "ss", "type", "vdw", "x", "y", "z"),
}
READABLE_NAMES = WRITABLE_ATOM_PROPERTIES | {
    *("ID", "cartoon", "elec_radius", "explicit_degree", "explicit_valence", "flags"),
    *("geom", "index", "label", "model", "numeric_type", "oneletter"),
    *("protons", "rank", "reps", "state", "stereo", "text_type", "valence"),
}
EXPRESSION_CALLS = {"abs", "float", "int", "len", "max", "min", "round", "str"}
EXPRESSION_NODES = (
    *(ast.Module, ast.Expr, ast.Assign, ast.AugAssign, ast.Name, ast.Constant),
    *(ast.BinOp, ast.UnaryOp, ast.BoolOp, ast.Compare, ast.IfExp, ast.Subscript),
    *(ast.Tuple, ast.List, ast.JoinedStr, ast.FormattedValue, ast.Slice, ast.Call),
    *(ast.expr_context, ast.operator, ast.unaryop, ast.boolop, ast.cmpop),
)
PYTHON_NODES = (
    *EXPRESSION_NODES,
    *(ast.For, ast.While, ast.If, ast.Break, ast.Continue, ast.Pass, ast.Dict),
    *(ast.Set, ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp),
    *(ast.comprehension, ast.Attribute, ast.Starred, ast.keyword, ast.Assert),
)
RESERVED_NAMES = {"cmd", "util"}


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


class _GuardedCommands:
    """Expose the allowed commands and check every call."""

    def __init__(self, prefix: str = "") -> None:
        self._prefix = prefix

    def __getattr__(self, name: str):
        if name == "util" and not self._prefix:
            return _GuardedCommands("util.")
        return lambda *args, **kwargs: _call(self._prefix + name, args, kwargs)


def _resolve(name: str):
    if name not in ALLOWED_COMMANDS:
        raise RuntimeError(f"PyMOL command is not allowed in AI responses: {name}")
    if name in cmd.keyword:
        return cmd.keyword[name][0]
    function = cmd
    for part in name.split("."):
        function = getattr(function, part)
    return function


def _call(name: str, args: tuple, kwargs: dict):
    function = _resolve(name)
    bound = inspect.signature(function).bind(*args, **kwargs)
    _validate_arguments(name, bound.arguments)
    if bound.arguments.get("space") is not None:
        # Evaluation would otherwise add the real builtins to the caller's dict.
        bound.arguments["space"] = {
            **bound.arguments["space"],
            "__builtins__": {key: SAFE_BUILTINS[key] for key in EXPRESSION_CALLS},
        }
    return function(*bound.args, **bound.kwargs)


def _validate_arguments(name: str, arguments: dict) -> None:
    for key in arguments:
        if key.startswith("_"):
            raise RuntimeError(f"Private argument is not allowed: {key}")
    for key in EVALUATED_ARGUMENTS.get(name, ()):
        _validate_value(arguments.get(key, ""))
    if name in EXPRESSION_COMMANDS:
        space = arguments.get("space")
        _validate_space(space)
        _validate_expression(arguments.get("expression", ""), set(space or ()))
    elif name in {"set", "unset"}:
        # PyMOL also resolves numbers and abbreviations.
        key = str(arguments.get("name", ""))
        if key not in setting.index_dict or key.startswith(FORBIDDEN_SETTINGS):
            raise RuntimeError(f"Setting is not allowed: {key}")
    elif name == "ray":
        if str(arguments.get("renderer", 0)) not in {"-1", "0"}:
            raise RuntimeError("External ray tracers are not allowed")
    elif name == "cgo_arrow":
        for key in ("atom1", "atom2"):
            if str(arguments.get(key, "")).lstrip().startswith("["):
                _validate_value(arguments[key])
    elif name.endswith("_style"):
        if (
            STYLE_FILE_ARGUMENTS & set(arguments)
            or str(arguments.get("style", "")).strip().lower() in STYLE_ACTIONS
        ):
            raise RuntimeError(f"{name} may only apply a style in AI responses")
    elif name == "spectrum":
        if str(arguments.get("expression", "count")) not in SPECTRUM_PROPERTIES:
            raise RuntimeError(f"spectrum accepts only {sorted(SPECTRUM_PROPERTIES)}")
    elif name == "fetch":
        if set(arguments) & {"path", "file"} or not re.fullmatch(
            r"[\w\s-]+", str(arguments.get("code", ""))
        ):
            raise RuntimeError("fetch accepts only accession codes")
    elif name in {"load", "load_traj"}:
        _validate_path(arguments, READ_SUFFIXES)
    elif name in WRITE_SUFFIXES:
        path = _validate_path(arguments, WRITE_SUFFIXES[name])
        if os.path.lexists(os.path.expanduser(os.path.expandvars(path))):
            raise RuntimeError(f"Refusing to overwrite an existing file: {path}")


def _validate_value(value: object) -> None:
    """Accept only numbers, words, and lists of them."""
    text = str(value).strip()
    if not text:
        return
    # Comments are absent from the syntax tree, but PyMOL drops characters such
    # as # before evaluating, so the text it evaluates is checked as well.
    if not re.fullmatch(r"[\w\s+\-.,()\[\]'\"]*", text, re.ASCII):
        raise RuntimeError(f"Unsafe value: {value}")
    for candidate in (text, re.sub(r"[^\w'\".\-\[\],]+", "", text)):
        try:
            nodes = list(ast.walk(ast.parse(candidate, mode="eval")))
        except (SyntaxError, ValueError) as error:
            raise RuntimeError(f"Unsafe value: {value}") from error
        for node in nodes:
            # A quoted text could be evaluated once more.
            nested = isinstance(node, ast.Constant) and not re.fullmatch(
                r"[\w\s.+-]*", str(node.value)
            )
            if nested or not isinstance(node, LITERAL_NODES):
                raise RuntimeError(f"Unsafe value: {value}")


def _validate_path(arguments: dict, suffixes: tuple[str, ...]) -> str:
    path = str(arguments.get("filename", ""))
    if (
        "://" in path
        or arguments.get("format")
        or arguments.get("plugin")
        # PyMOL appends .png to any other spelling, including .PNG.
        or not path.removesuffix(".gz").endswith(suffixes)
    ):
        raise RuntimeError(f"File is not allowed: {path}")
    return path


def _validate_space(space: object) -> None:
    """Accept only named data, so that no function reaches an expression."""
    if space is None:
        return
    if type(space) is not dict or not all(
        type(key) is str
        and key.isidentifier()
        and not key.startswith("_")
        and key not in EXPRESSION_CALLS
        for key in space
    ):
        raise RuntimeError("space must be a dict of plain names")
    pending, seen = list(space.values()), set()
    while pending:
        value = pending.pop()
        if id(value) in seen:
            continue
        seen.add(id(value))
        if type(value) is dict:
            pending += [*value.keys(), *value.values()]
        elif type(value) in (list, tuple, set):
            pending += value
        elif value is not None and type(value) not in (str, int, float, bool):
            raise RuntimeError("space may only contain data")


def _validate_expression(expression: object, names: set[str]) -> None:
    """Accept arithmetic and assignments over atom properties only."""
    if not isinstance(expression, str):
        raise RuntimeError("An atom expression must be a string")
    try:
        tree = ast.parse(expression.strip())
    except SyntaxError as error:
        raise RuntimeError(f"Invalid atom expression: {expression}") from error
    appends = set()
    called = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            function = node.func
            if (
                isinstance(function, ast.Attribute)
                and function.attr == "append"
                and isinstance(function.value, ast.Name)
            ):
                appends.add(function)
            elif isinstance(function, ast.Name) and function.id in EXPRESSION_CALLS:
                called.add(function)
            else:
                raise RuntimeError(f"Unsafe expression: {expression}")
    for node in ast.walk(tree):
        if node in appends or node in called:
            continue
        allowed = isinstance(node, EXPRESSION_NODES)
        if isinstance(node, ast.Name):
            allowed = node.id in (
                READABLE_NAMES | names
                if isinstance(node.ctx, ast.Load)
                else WRITABLE_ATOM_PROPERTIES
            )
        elif isinstance(node, ast.Subscript):
            allowed = isinstance(node.ctx, ast.Load)
        if not allowed:
            raise RuntimeError(f"Unsafe expression: {expression}")


def _validate_python_code(code: str) -> None:
    """Accept plain control flow whose only method calls are cmd.<command>()."""
    tree = ast.parse(code, filename="<pymol-ai>", mode="exec")
    methods = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Name) and node.func.id in SAFE_BUILTINS:
            continue
        name = ast.unparse(node.func).removeprefix("cmd.")
        if not isinstance(node.func, ast.Attribute) or name not in ALLOWED_COMMANDS:
            raise RuntimeError(f"Call is not allowed in AI responses: {name}")
        methods.update(
            part for part in ast.walk(node.func) if isinstance(part, ast.Attribute)
        )
    for node in ast.walk(tree):
        if not isinstance(node, PYTHON_NODES):
            raise RuntimeError(
                f"Unsupported Python syntax in AI response: {type(node).__name__}"
            )
        if isinstance(node, ast.Attribute) and node not in methods:
            raise RuntimeError(f"Attribute access is not allowed: {node.attr}")
        if isinstance(node, ast.Name) and (
            node.id.startswith("_")
            or not isinstance(node.ctx, ast.Load)
            and node.id in RESERVED_NAMES | set(SAFE_BUILTINS)
        ):
            raise RuntimeError(f"Name is not allowed: {node.id}")


def _run_pymol_command(line: str) -> None:
    """Run one command without PyMOL's parser, which falls back to Python."""
    name = re.split(r"[\s,]", line, maxsplit=1)[0]
    if ";" in line:
        raise RuntimeError("Multiple PyMOL commands on one line are not allowed")
    function = _resolve(name)
    mode = cmd.keyword[name][4] if name in cmd.keyword else parsing.STRICT
    args, kwargs = parsing.prepare_call(
        function, parsing.parse_arg(line, mode=mode, _self=cmd), mode, name, _self=cmd
    )
    if kwargs.get("_self") is cmd:  # added by prepare_call
        del kwargs["_self"]
    _call(name, tuple(args), kwargs)


def _execute_blocks(blocks: list[tuple[str, str]]) -> None:
    """Execute extracted code blocks inside the active PyMOL session."""
    for lang, code in blocks:
        if not _has_executable_content(lang, code):
            continue

        print(f" [ai] Executing ({lang}):\n{code}\n")
        if lang == "python":
            _validate_python_code(code)
            guarded = _GuardedCommands()
            namespace = {
                "cmd": guarded,
                "util": guarded.util,
                "__builtins__": SAFE_BUILTINS,
            }
            exec(compile(code, "<pymol-ai>", "exec"), namespace, namespace)
            continue

        for line in code.splitlines():
            line = line.strip()
            if line and not line.startswith("#"):
                _run_pymol_command(line)
