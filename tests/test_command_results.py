"""Every JSON-capable command must return a result on each exit path."""

import ast
import inspect
from argparse import _SubParsersAction

import pytest

from mdtbx.cli import create_parser


def _commands():
    parser = create_parser()
    action = next(a for a in parser._actions if isinstance(a, _SubParsersAction))
    return {
        name: subparser.get_default("func")
        for name, subparser in action.choices.items()
        if subparser.get_default("json_result") is not False
    }


@pytest.mark.parametrize("name", sorted(_commands()))
def test_run_returns_a_result(name):
    function = ast.parse(inspect.getsource(_commands()[name])).body[0]
    nested = {
        node
        for child in ast.walk(function)
        if child is not function and isinstance(child, ast.FunctionDef)
        for node in ast.walk(child)
    }
    returns = [
        node
        for node in ast.walk(function)
        if isinstance(node, ast.Return) and node not in nested
    ]
    assert returns
    assert all(node.value is not None for node in returns)
    last = function.body[-1]
    while isinstance(last, ast.With):
        last = last.body[-1]
    assert isinstance(last, ast.Return)
