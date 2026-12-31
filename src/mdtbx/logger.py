"""Log to stderr: coloured on a terminal, plain framed text in a file."""

import logging
import time

from rich.box import ROUNDED
from rich.console import Console, Group
from rich.highlighter import ReprHighlighter
from rich.panel import Panel
from rich.table import Table
from rich.text import Text

STYLES = {
    logging.DEBUG: ("·", "dim"),
    logging.INFO: ("●", "cyan"),
    logging.WARNING: ("▲", "bold yellow"),
    logging.ERROR: ("✖", "bold red"),
    logging.CRITICAL: ("✖", "bold white on red"),
}
FILE_WIDTH = 100
MAX_VALUE_LENGTH = 300


def _console() -> Console:
    # Created per use so that a redirected stderr is honoured.
    console = Console(stderr=True)
    return console if console.is_terminal else Console(stderr=True, width=FILE_WIDTH)


class _Handler(logging.Handler):
    def emit(self, record: logging.LogRecord) -> None:
        try:
            symbol, style = STYLES.get(record.levelno, ("●", "cyan"))
            line = Text(time.strftime("%H:%M:%S", time.localtime(record.created)))
            line.stylize("dim")
            line.append(f"  {symbol} ", style=style)
            if record.levelno >= logging.WARNING:
                line.append(f"{record.levelname}  ", style=style)
            message = Text(record.getMessage())
            ReprHighlighter().highlight(message)
            line.append_text(message)
            if record.levelno >= logging.WARNING:
                line.append(f"  ({record.filename}:{record.lineno})", style="dim")
            if record.exc_info:
                line.append("\n" + logging.Formatter().formatException(record.exc_info))
            console = _console()
            console.print(line, soft_wrap=not console.is_terminal)
        except Exception:
            self.handleError(record)


def generate_logger(logger_name: str) -> logging.Logger:
    logger = logging.getLogger(logger_name)
    if not logger.handlers:
        logger.addHandler(_Handler())
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    return logger


def _format(value: object) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    if isinstance(value, dict):
        text = "\n".join(f"{key}: {_format(item)}" for key, item in value.items())
    elif isinstance(value, list | tuple):
        separator = "\n" if any(len(str(item)) > 20 for item in value) else " "
        text = separator.join(_format(item) for item in value)
    else:
        text = str(value)
    if len(text) > MAX_VALUE_LENGTH:
        text = f"{text[:MAX_VALUE_LENGTH]} … ({len(text)} characters)"
    return text


def print_panel(title: str, values: dict, *, style: str, footer: str = "") -> None:
    """Print a framed key-value table to stderr."""
    table = Table.grid(padding=(0, 2))
    table.add_column(style="bold")
    table.add_column(overflow="fold")
    for key, value in values.items():
        if value is None or value == "" or value == [] or value == {}:
            continue
        text = Text(_format(value))
        ReprHighlighter().highlight(text)
        table.add_row(str(key), text)
    if not table.row_count and not footer:
        _console().print(Text(title, style=f"bold {style}"))
        return
    body = Group(table, Text(footer, style="dim")) if footer else table
    _console().print(
        Panel(
            body,
            title=Text(title, style=f"bold {style}"),
            title_align="left",
            border_style=style,
            box=ROUNDED,
        )
    )
