"""PyMOL commands; importing this package registers them all."""

import importlib

from pymol import cmd

from .ai import ai_clear, ai_history, ai_status, claude_cmd, codex_cmd
from .alias import f
from .arrow import cgo_arrow
from .builder import addace, addnme, rename_atomname_renumber
from .morph import morph
from .pca import show_pca_mode_from_npz
from .scene import comangle, comdihedral, comdist, ls_res, set_movo, super_all
from .selector import (
    find_ssbond,
    select_ion,
    select_lipid,
    select_nonh,
    select_protein,
    select_template,
    select_water,
)
from .settings import default_settings, laboo_settings, my_settings
from .style_sources import install as _install_style_sources
from .visualizer import color_baker, color_plddt, load_as, ray_png

_FUNCTIONS = (
    addace,
    addnme,
    ai_clear,
    ai_history,
    ai_status,
    cgo_arrow,
    color_baker,
    color_plddt,
    comangle,
    comdihedral,
    comdist,
    default_settings,
    f,
    find_ssbond,
    laboo_settings,
    load_as,
    ls_res,
    morph,
    my_settings,
    ray_png,
    rename_atomname_renumber,
    select_ion,
    select_lipid,
    select_nonh,
    select_protein,
    select_template,
    select_water,
    set_movo,
    show_pca_mode_from_npz,
    super_all,
)
COMMANDS = {function.__name__: function for function in _FUNCTIONS}
COMMANDS |= {"claude": claude_cmd, "codex": codex_cmd}

# Renderer packages are optional: one missing must not disable the others.
_STYLES = {
    "cuemol_style": ("cuemol_style",),
    "molstar_style": ("molstar_style",),
    "chimerax_style": ("chimerax_style",),
    "blender_style": ("blender_style", "blender_load_oxdna"),
}


def _load_styles():
    loaded = []
    for name, exports in _STYLES.items():
        try:
            module = importlib.import_module(f".{name}", __name__)
        except ModuleNotFoundError as error:
            print(f" pymol_plugins: {name} is unavailable ({error})")
            continue
        module.__init_plugin__()
        # The submodule shares its name with the command it exports.
        globals().update({item: getattr(module, item) for item in exports})
        loaded.extend(exports)
    return loaded


for _name, _function in COMMANDS.items():
    cmd.extend(_name, _function)
_style_names = _load_styles()
_install_style_sources()
my_settings()

__all__ = [function.__name__ for function in _FUNCTIONS]
__all__ += ["claude_cmd", "codex_cmd", *_style_names]
