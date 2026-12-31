"""List, print, and link the bundled agent skills."""

import argparse
import re
from pathlib import Path

import yaml

SKILLS = Path(__file__).resolve().parents[1] / "skills"
DESTINATIONS = ("~/.claude/skills", "~/.codex/skills")


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "skill",
        help="List, print, or link the agent skills",
        description=(
            "Without a name, list the bundled skills. With a name, print that "
            "skill. 'install' links every skill into the agents' directories."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("name", nargs="?", help="Skill name, or 'install'")
    parser.add_argument(
        "--path", action="store_true", help="Print the directory instead of the text"
    )
    parser.add_argument(
        "--dest",
        nargs="+",
        default=list(DESTINATIONS),
        help="Directories that 'install' links the skills into",
    )
    parser.set_defaults(func=run, framed_log=False)


def read_skill(directory: Path) -> tuple[dict, str]:
    text = (directory / "SKILL.md").read_text(encoding="utf-8")
    match = re.match(r"---\n(.*?)\n---\n(.*)", text, re.DOTALL)
    if not match:
        raise ValueError(f"{directory.name}/SKILL.md has no front matter")
    return yaml.safe_load(match[1]), match[2]


def available() -> dict[str, Path]:
    return {path.parent.name: path.parent for path in sorted(SKILLS.glob("*/SKILL.md"))}


def install(destinations: list[str]) -> list[str]:
    links = [
        (Path(destination).expanduser() / name, source)
        for destination in destinations
        for name, source in available().items()
    ]
    for link, source in links:
        occupied = link.exists() or link.is_symlink()
        if occupied and not (link.is_symlink() and link.resolve() == source):
            raise FileExistsError(f"Refusing to replace {link}")
    created = []
    for link, source in links:
        if not link.is_symlink():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(source, target_is_directory=True)
            created.append(str(link))
    return created


def run(args):
    skills = available()
    if args.name == "install":
        created = install(args.dest)
        print("\n".join(created) or "All skills are already linked")
        return {"linked": created}
    if args.name is None:
        descriptions = {
            name: read_skill(directory)[0]["description"]
            for name, directory in skills.items()
        }
        for name, description in descriptions.items():
            print(f"{name}\n    {description}")
        print("\nRead one with: mdtbx skill NAME")
        return {"skills": descriptions}
    if args.name not in skills:
        raise ValueError(
            f"Unknown skill {args.name!r}; choose from {', '.join(skills)}"
        )
    directory = skills[args.name]
    if args.path:
        print(directory)
    else:
        print((directory / "SKILL.md").read_text(encoding="utf-8"), end="")
    return {"name": args.name, "path": str(directory)}
