"""Display presets."""

from pymol import cmd


def default_settings():
    cmd.reinitialize("settings")


def laboo_settings():
    default_settings()
    cmd.set("sphere_scale", 0.22)
    cmd.set("sphere_scale", 0.22, "elem C+N+O+S+Cl+F+Na+Mg")
    cmd.set("sphere_scale", 0.13, "elem H")
    cmd.set("hide_long_bonds", 1)
    cmd.set("dash_gap", 0)
    cmd.set("dash_gap", 0.15)
    cmd.set("dash_length", 0.05)
    cmd.set("dash_round_ends", 0)
    cmd.set("dash_radius", 0.05)
    cmd.set("label_size", 18)
    cmd.set("cartoon_loop_radius", 0.1)
    cmd.set("cartoon_putty_radius", 0.2)
    cmd.set("cartoon_oval_length", 0.8)
    cmd.set("cartoon_gap_cutoff", 0)
    cmd.set("cartoon_rect_length", 1.2)
    cmd.set("label_digits", 3)
    cmd.set("ray_opaque_background", 0)
    cmd.set("dash_length", 0.2500)
    cmd.set("retain_order", 1)
    cmd.set("pdb_retain_ids", 1)
    cmd.set("suspend_undo_atom_count", 0)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.05)
    cmd.set("ray_trace_color", "gray37")
    # cmd.bg_color("white")
    cmd.set("fog", 1)
    cmd.set("ambient", 0.66)
    cmd.set("reflect", 0)
    cmd.set("spec_reflect", 0.08)
    cmd.set("light_count", 2)


def my_settings():
    default_settings()
    # save setting
    cmd.set("pdb_reformat_names_mode", 2)
    cmd.set("retain_order", 1)
    cmd.set("pdb_retain_ids", 1)
    # cmd.set("pdb_connect_all", "off")  # unknown setting in current PyMOL version
    # cmd.set("cartoon_highlight_color", "grey50")

    # visualization setting
    cmd.set("ray_shadows", "0")
    cmd.set("ray_trace_mode", "1")
    cmd.set("spec_reflect", "0")
    cmd.set("cartoon_tube_radius", "0.5")
    cmd.set("ambient", "0.4")
    cmd.set("ray_trace_color", "black")
