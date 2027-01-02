"""Exclude managed molecular copies from renderer source readers."""

from functools import wraps
from importlib import import_module


def _source_selection(cmd, selection):
    owner = cmd._pymol
    session = owner.session
    generated = set()
    for attribute, key in (
        ("chimerax_style_state", "views"),
        ("blender_style_in_pymol", "entries"),
    ):
        state = getattr(session, attribute, {})
        for entry in state.get(key, {}).values():
            generated.update(entry.get("objects", ()))
    for attribute in ("_cuemol_style_manager", "_molstar_style_manager"):
        manager = getattr(owner, attribute, None)
        if manager is not None:
            for entry in manager.entries.values():
                generated.update(entry.generated)
    existing = set(cmd.get_names("objects"))
    molecules = sorted(
        name for name in generated & existing if cmd.get_type(name) == "object:molecule"
    )
    if not molecules:
        return selection
    excluded = " or ".join("%" + name for name in molecules)
    return f"({selection}) and not ({excluded})"


def _filter_reader(reader, *, method=False):
    if getattr(reader, "_mdtbx_source_filter", False):
        return reader

    @wraps(reader)
    def filtered(owner, selection, *args, **kwargs):
        cmd = owner.cmd if method else owner
        return reader(owner, _source_selection(cmd, selection), *args, **kwargs)

    filtered._mdtbx_source_filter = True
    return filtered


_READERS = (
    # ("blender_style_in_pymol.controller", "Manager", "_source"),
    # ("chimerax_style_in_pymol.controller", None, "source_selection"),
    # ("cuemol_style_in_pymol.source", None, "read"),
    # ("molstar_style_in_pymol.source", None, "read"),
)


def install():
    """Adapt the installed source readers, including GUI and refresh entry points."""
    for module_name, class_name, reader_name in _READERS:
        try:
            owner = import_module(module_name)
        except ModuleNotFoundError:
            continue
        if class_name is not None:
            owner = getattr(owner, class_name)
        reader = _filter_reader(
            getattr(owner, reader_name), method=class_name is not None
        )
        setattr(owner, reader_name, reader)
