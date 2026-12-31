import argparse
from pathlib import Path

from ..logger import generate_logger

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "SUBCMD_NAME",
        help="HELP_TEXT",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-i", "--input", required=True, help="Input file")
    parser.add_argument("-o", "--output", default="output.dat", help="Output file")
    parser.set_defaults(func=run)


def run(args):
    source = Path(args.input)
    if not source.is_file():
        raise FileNotFoundError(f"Input file not found: {source}")
    raise NotImplementedError
    LOGGER.info("Wrote %s", args.output)
    return {"output": args.output, "unit": "nm"}
